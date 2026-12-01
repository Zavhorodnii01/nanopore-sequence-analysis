from nanopore_pipeline.api.jobs import Job, JobRegistry


def test_fast_job_outcome_is_not_replaced_by_submit_preview():
    registry = JobRegistry(max_workers=1)
    job = Job(job_id="fast", sample_id=1)
    finished = {"selected": "flye", "outcome": {"status": "flye_success"}}
    registry.set_assembly(job, finished)
    registry.set_initial_assembly(job, {"selected": "flye", "outcome": None})
    assert job.assembly == finished
    registry._pool.shutdown()
