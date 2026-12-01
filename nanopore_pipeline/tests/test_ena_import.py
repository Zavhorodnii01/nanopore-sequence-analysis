"""ENA run import tests using temporary files and mocked HTTP only (no network)."""
import gzip
import hashlib

import httpx
import pytest

from config import settings
from nanopore_pipeline.api import ena_import, sample_storage
from nanopore_pipeline.tests.test_api_contract import client  # isolated temporary DB fixture


@pytest.mark.parametrize('source', [
    'https://evil.example/ena/browser/view/DRR198813',
    'http://www.ebi.ac.uk/ena/browser/view/DRR198813',
    'https://www.ebi.ac.uk@evil.example/ena/browser/view/DRR198813',
    'PRJDB9013',
])
def test_refuses_non_run_or_unsafe_links(source):
    with pytest.raises(ena_import.EnaError):
        ena_import.parse_run_source(source)


def test_rejects_unsafe_file_redirect():
    with pytest.raises(ena_import.EnaError):
        ena_import.check_redirect_target('https://ftp.sra.ebi.ac.uk/vol1/fastq/a', 'https://localhost/private')


def test_mocked_ena_preview_download_and_registration(client, tmp_path, monkeypatch):
    payload = gzip.compress(b'@read1\nACGT\n+\nIIII\n')
    class ResponseStream(httpx.SyncByteStream):
        def __iter__(self):
            yield payload
    metadata = {'run_accession': 'DRR198813', 'scientific_name': 'E. coli',
                'instrument_platform': 'OXFORD_NANOPORE',
                'fastq_ftp': 'ftp.sra.ebi.ac.uk/vol1/fastq/DRR198/DRR198813/DRR198813.fastq.gz',
                'fastq_bytes': str(len(payload)), 'fastq_md5': hashlib.md5(payload).hexdigest()}
    def serve(request):
        if request.url.host == 'www.ebi.ac.uk':
            return httpx.Response(200, json=[metadata])
        assert request.url.host == 'ftp.sra.ebi.ac.uk'
        return httpx.Response(200, stream=ResponseStream(), headers={'content-type': 'application/gzip'})
    monkeypatch.setattr(ena_import, '_transport', httpx.MockTransport(serve))
    monkeypatch.setattr(ena_import, 'imports', ena_import.ImportRegistry(synchronous=True))
    monkeypatch.setattr(settings, 'DISK_FREE_RESERVE_BYTES', 0)
    preview = client.get('/api/ena/preview', params={'source': 'DRR198813'})
    assert preview.status_code == 200 and preview.json()['importable']
    result = client.post('/api/ena/imports', json={'source': 'DRR198813'})
    assert result.status_code == 202 and result.json()['status'] == 'succeeded'
    sample = client.get(f"/api/samples/{result.json()['sample_id']}").json()
    assert sample['provenance']['accession'] == 'DRR198813'
    assert sample['created_at'].endswith('Z')
    assert list((tmp_path / 'samples').rglob('*.gz'))[0].read_bytes() == payload
    assert client.post('/api/ena/imports', json={'source': 'DRR198813'}).status_code == 409


@pytest.mark.parametrize('bad_checksum', [False, True])
def test_download_integrity_and_cleanup(tmp_path, monkeypatch, bad_checksum):
    payload = gzip.compress(b'@read1\nACGT\n+\nIIII\n')
    class ResponseStream(httpx.SyncByteStream):
        def __iter__(self):
            yield payload
    monkeypatch.setattr(settings, 'SAMPLES_DIR', tmp_path)
    monkeypatch.setattr(settings, 'DISK_FREE_RESERVE_BYTES', 0)
    monkeypatch.setattr(ena_import, '_transport', httpx.MockTransport(
        lambda request: httpx.Response(200, stream=ResponseStream(), headers={'content-type': 'application/gzip'})))
    registered = []
    monkeypatch.setattr(sample_storage, 'register_new_sample', lambda *args, **kwargs: registered.append((args, kwargs)) or 42)
    job = ena_import.ImportJob(import_id='test', accession='DRR198813',
        file_url='https://ftp.sra.ebi.ac.uk/vol1/fastq/test.fastq.gz', file_name='test.fastq.gz',
        bytes_total=len(payload), md5='0' * 32 if bad_checksum else hashlib.md5(payload).hexdigest(),
        metadata={'scientific_name': 'E. coli', 'instrument_platform': 'OXFORD_NANOPORE'})
    registry = ena_import.ImportRegistry(synchronous=True)
    if bad_checksum:
        with pytest.raises(ena_import.EnaError, match='MD5 mismatch'):
            ena_import.download_and_register(job, registry)
        assert not registered
        assert not list(tmp_path.rglob('*.gz'))
    else:
        assert ena_import.download_and_register(job, registry) == 42
        assert registered[0][1]['provenance']['accession'] == 'DRR198813'
        assert list(tmp_path.rglob('*.gz'))[0].read_bytes() == payload
    assert not sample_storage.partial_files(tmp_path)
