from katalistseek import ui_jobs


def setup_function(_):
    ui_jobs.reset_jobs()


def test_sync_job_runs_and_stores_result():
    def worker(h): h.set_result(42)
    ui_jobs.start_job("j", "tgt", worker, _sync=True)
    st = ui_jobs.get_job("j")
    assert st["status"] == "done" and st["result"] == 42 and st["target"] == "tgt"


def test_guard_no_restart_for_same_target():
    calls = []
    def worker(h): calls.append(1); h.set_result(len(calls))
    ui_jobs.start_job("j", "tgt", worker, _sync=True)
    ui_jobs.start_job("j", "tgt", worker, _sync=True)   # same target, already done -> no-op
    assert len(calls) == 1
    assert ui_jobs.get_job("j")["result"] == 1


def test_new_target_restarts():
    calls = []
    def worker(h): calls.append(1)
    ui_jobs.start_job("j", "t1", worker, _sync=True)
    ui_jobs.start_job("j", "t2", worker, _sync=True)   # different target -> runs again
    assert len(calls) == 2


def test_worker_exception_sets_error():
    def worker(h): raise RuntimeError("boom")
    ui_jobs.start_job("j", "tgt", worker, _sync=True)
    st = ui_jobs.get_job("j")
    assert st["status"] == "error" and "boom" in st["error"]


def test_progress_and_reset():
    def worker(h): h.set_progress(3, 5)
    ui_jobs.start_job("j", "tgt", worker, _sync=True)
    assert ui_jobs.get_job("j")["progress"] == {"done": 3, "total": 5}
    ui_jobs.reset_jobs()
    assert ui_jobs.get_job("j") is None
