"""Streaming upload and sample storage tests using temporary files only."""
from config import settings
from nanopore_pipeline.api import sample_storage
from nanopore_pipeline.tests.test_api_contract import client  # isolated temporary DB fixture


def test_local_uploads_do_not_replace_existing_files(client, tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "DISK_FREE_RESERVE_BYTES", 0)
    first = client.post('/api/samples/upload', files={'file': ('reads.fa', b'>a\nACGT\n')})
    second = client.post('/api/samples/upload', files={'file': ('reads.fa', b'>b\nTTTT\n')})
    assert first.status_code == second.status_code == 201
    assert first.json()['id'] != second.json()['id']
    assert (tmp_path / 'samples' / 'reads.fa').read_bytes() == b'>a\nACGT\n'
    assert (tmp_path / 'samples' / 'reads_2.fa').read_bytes() == b'>b\nTTTT\n'
    assert first.json()['created_at'].endswith('Z')


def test_upload_limit_rejects_and_cleans_partial(client, tmp_path, monkeypatch):
    monkeypatch.setattr(settings, 'MAX_UPLOAD_BYTES', 4)
    monkeypatch.setattr(settings, 'DISK_FREE_RESERVE_BYTES', 0)
    response = client.post('/api/samples/upload', files={'file': ('reads.fa', b'>a\nACGT\n')})
    assert response.status_code == 413
    assert not list((tmp_path / 'samples').glob('*.fa'))
    assert not sample_storage.partial_files(tmp_path / 'samples')


def test_incomplete_multipart_does_not_register_sample(client, tmp_path, monkeypatch):
    monkeypatch.setattr(settings, 'DISK_FREE_RESERVE_BYTES', 0)
    body = b'--boundary\r\nContent-Disposition: form-data; name="file"; filename="x.fa"\r\n\r\n>r\nACGT\n'
    response = client.post('/api/samples/upload', content=body, headers={'content-type': 'multipart/form-data; boundary=boundary'})
    assert response.status_code == 422
    assert not list((tmp_path / 'samples').glob('*.fa'))
    assert not sample_storage.partial_files(tmp_path / 'samples')
