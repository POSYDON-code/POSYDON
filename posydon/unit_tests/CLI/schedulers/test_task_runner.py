"""Unit tests of posydon/CLI/schedulers/task_runner.py"""

__authors__ = [
    "Seth Gossage <seth.gossage@northwestern.edu>",
]

import os
import sys

import pytest

# import the module which will be tested
import posydon.CLI.schedulers.task_runner as totest

# a command writing the task environment to stdout
PRINT_ENV = [sys.executable, "-c",
             "import os, sys; print(' '.join(os.environ['POSYDON_ARRAY_' + k]"
             " for k in ['JOB_ID', 'TASK_ID', 'TASK_COUNT', 'TASK_MIN']),"
             " sys.argv[1:])", "{task_id}", "{job_id}"]


@pytest.fixture
def clean_env(monkeypatch):
    for var in totest.RANK_ENV_VARS + ('POSYDON_ARRAY_JOB_ID', 'PBS_JOBID',
                                       'POSYDON_QUEUE_ID', 'SLURM_JOB_ID',
                                       'SLURM_ARRAY_JOB_ID'):
        monkeypatch.delenv(var, raising=False)
    return monkeypatch


class TestHelpers:

    def test_get_rank(self, clean_env):
        assert totest.get_rank({}) is None
        assert totest.get_rank({'PMI_RANK': '3'}) == 3
        assert totest.get_rank({'PALS_RANKID': '1', 'PMI_RANK': '3'}) == 1
        assert totest.get_rank({'PALS_RANKID': 'x', 'PMI_RANK': '3'}) == 3
        assert totest.get_rank() is None
        clean_env.setenv('OMPI_COMM_WORLD_RANK', '5')
        assert totest.get_rank() == 5

    def test_get_job_id(self, clean_env):
        assert totest.get_job_id({}) == "0"
        assert totest.get_job_id({'PBS_JOBID': '1234.crux-pbs-01'}) == "1234"
        assert totest.get_job_id({'PBS_JOBID': '99[2].server'}) == "99"
        assert totest.get_job_id({'POSYDON_ARRAY_JOB_ID': '7',
                                  'PBS_JOBID': '1234.server'}) == "7"
        assert totest.get_job_id({'SLURM_JOB_ID': '12'}) == "12"
        assert totest.get_job_id({'SLURM_JOB_ID': '12',
                                  'SLURM_ARRAY_JOB_ID': '10'}) == "10"
        assert totest.get_job_id() == "0"

    def test_get_queue_id(self, clean_env):
        clean_env.delenv('POSYDON_QUEUE_ID', raising=False)
        assert totest.get_queue_id({'POSYDON_QUEUE_ID': '12_1700000000',
                                    'PBS_JOBID': '12.server'}) == \
            "12_1700000000"
        assert totest.get_queue_id({'PBS_JOBID': '12.server'}) == "12"
        assert totest.get_queue_id() == "0"

    def test_get_my_tasks(self):
        assert totest.get_my_tasks(0, 3, ntasks=8) == [0, 3, 6]
        assert totest.get_my_tasks(2, 3, ntasks=8) == [2, 5]
        assert totest.get_my_tasks(1, 2, task_ids=[1, 4, 9]) == [4]
        assert totest.get_my_tasks(5, 6, ntasks=3) == []

    def test_parse_task_ids(self):
        assert totest.parse_task_ids("1,2,5-7") == [1, 2, 5, 6, 7]
        assert totest.parse_task_ids("3,,4") == [3, 4]


class TestRunTask:

    def test_run_task_with_log(self, tmp_path):
        log = str(tmp_path / "logs" / "task_{job_id}_{task_id:03d}.out")
        code = totest.run_task(PRINT_ENV, 4, "42", 10, log_file=log)
        assert code == 0
        output = (tmp_path / "logs" / "task_42_004.out").read_text()
        assert output.strip() == "42 4 10 0 ['4', '42']"

    def test_run_task_without_log(self, capfd):
        code = totest.run_task(PRINT_ENV, 1, "5", 2)
        assert code == 0
        assert "5 1 2 0 ['1', '5']" in capfd.readouterr().out

    @pytest.mark.parametrize("with_log", [True, False])
    def test_run_task_has_no_input(self, tmp_path, with_log):
        # a question to the user gets end-of-file at once instead of reading
        # the runner's own input (here a pipe answering "y")
        ask = [sys.executable, "-c",
               "import sys\n"
               "try:\n"
               "    sys.exit(0 if input('Continue? ') == 'y' else 8)\n"
               "except EOFError:\n"
               "    sys.exit(7)"]
        log = str(tmp_path / "task.out") if with_log else None
        read_end, write_end = os.pipe()
        os.write(write_end, b"y\n")
        saved_stdin = os.dup(0)
        os.dup2(read_end, 0)
        try:
            code = totest.run_task(ask, 0, "1", 1, log_file=log)
        finally:
            os.dup2(saved_stdin, 0)
            for fd in (saved_stdin, read_end, write_end):
                os.close(fd)
        assert code == 7

    def test_run_task_log_in_cwd(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        code = totest.run_task([sys.executable, "-c", "exit(3)"], 0, "1", 1,
                               log_file="task_{task_id}.out")
        assert code == 3
        assert (tmp_path / "task_0.out").exists()


class TestMain:

    def test_parse_args_errors(self):
        with pytest.raises(SystemExit):
            totest.parse_args(["--nranks", "1", "--ntasks", "2"])
        with pytest.raises(SystemExit):
            totest.parse_args(["--nranks", "1", "--", "echo"])

    def test_parse_args(self):
        args = totest.parse_args(["--nranks", "2", "--task-ids", "1,3",
                                  "--", "echo", "{task_id}"])
        assert args.task_ids == [1, 3]
        assert args.command == ["echo", "{task_id}"]
        args = totest.parse_args(["--nranks", "2", "--ntasks", "3",
                                  "echo"])
        assert args.command == ["echo"]

    def test_main_ranks(self, tmp_path, clean_env):
        log = str(tmp_path / "t_{task_id}.out")
        clean_env.setenv('PBS_JOBID', '777.crux-pbs')
        for rank in range(2):
            clean_env.setenv('PALS_RANKID', str(rank))
            assert totest.main(["--nranks", "2", "--ntasks", "3", "--log",
                                log, "--"] + PRINT_ENV) == 0
        for task in range(3):
            output = (tmp_path / f"t_{task}.out").read_text()
            assert output.startswith(f"777 {task} 3 0")

    def test_main_task_ids(self, tmp_path, clean_env):
        log = str(tmp_path / "t_{task_id}.out")
        assert totest.main(["--nranks", "1", "--rank", "0", "--task-ids",
                            "2,5", "--log", log, "--"] + PRINT_ENV) == 0
        assert (tmp_path / "t_5.out").read_text().startswith("0 5 6 0")
        assert totest.main(["--nranks", "1", "--task-ids", "2",
                            "--task-count", "10", "--log", log, "--"]
                           + PRINT_ENV) == 0
        assert (tmp_path / "t_2.out").read_text().startswith("0 2 10 0")
        # no tasks given: count 0
        assert totest.main(["--nranks", "1", "--task-ids", ",", "--"]
                           + PRINT_ENV) == 0

    def test_main_failures(self, tmp_path, clean_env, capsys):
        # cannot determine the rank
        assert totest.main(["--nranks", "2", "--ntasks", "2", "--",
                            "true"]) == 1
        assert "cannot determine the MPI rank" in capsys.readouterr().err
        # failing task
        assert totest.main(["--nranks", "1", "--ntasks", "1", "--log",
                            str(tmp_path / "x.out"), "--", sys.executable,
                            "-c", "exit(2)"]) == 1
        assert "task 0 failed with exit code 2" in capsys.readouterr().err


def test_shell_braces_are_kept(tmp_path):
    """Only POSYDON placeholders are replaced in commands."""
    log = str(tmp_path / "t.out")
    code = totest.run_task(["echo", "${FILE}", "{task_id:03d}"], 5, "1", 6,
                           log_file=log)
    assert code == 0
    assert open(log).read().strip() == "${FILE} 005"


class TestFailures:

    def test_failures_recorded_and_exit_zero(self, tmp_path, clean_env,
                                             capsys):
        clean_env.setenv('POSYDON_QUEUE_ID', '9_100')
        failures = tmp_path / "q"
        fail_odd = [sys.executable, "-c",
                    "import sys; sys.exit(int(sys.argv[1]) % 2)", "{task_id}"]
        assert totest.main(["--nranks", "1", "--ntasks", "4", "--failures",
                            str(failures), "--"] + fail_odd) == 0
        assert (failures / "9_100.failed" / "rank0").read_text() == \
            "task 1\ntask 3\n"
        assert "task 1 failed with exit code 1" in capsys.readouterr().err
        # all tasks succeed: nothing recorded
        assert totest.main(["--nranks", "1", "--ntasks", "2", "--rank", "0",
                            "--failures", str(tmp_path / "ok"), "--",
                            "true"]) == 0
        assert not (tmp_path / "ok").exists()

    def test_queue_timeout_recorded(self, tmp_path, clean_env, monkeypatch):
        clean_env.setenv('POSYDON_QUEUE_ID', '9_200')
        queue_class = totest.TaskQueue
        monkeypatch.setattr(totest, "TaskQueue", lambda *args: queue_class(
            *args, timeout=0.05, poll=0.01))
        # rank 1 of 2 waits for a counter that rank 0 never creates
        assert totest.main(["--nranks", "2", "--rank", "1", "--ntasks", "5",
                            "--queue", str(tmp_path / "q"), "--failures",
                            str(tmp_path / "q"), "--", "true"]) == 0
        assert "rank 1:" in (tmp_path / "q" / "9_200.failed" /
                             "rank1").read_text()


class TestQueue:

    def test_main_with_queue(self, tmp_path, clean_env):
        log = str(tmp_path / "t_{task_id}.out")
        queue_dir = str(tmp_path / "queue")
        clean_env.setenv('POSYDON_QUEUE_ID', 'run1')
        # ranks run one after another here: rank 0 takes its own task and
        # then all tasks nobody has taken
        assert totest.main(["--rank", "0", "--nranks", "2", "--ntasks", "5",
                            "--queue", queue_dir, "--log", log, "--"]
                           + PRINT_ENV) == 0
        assert sorted(os.listdir(tmp_path)) == [
            "queue", "t_0.out", "t_2.out", "t_3.out", "t_4.out"]
        assert totest.main(["--rank", "1", "--nranks", "2", "--task-ids",
                            "0-4", "--queue", queue_dir, "--log", log, "--"]
                           + PRINT_ENV) == 0
        assert (tmp_path / "t_1.out").exists()
        assert sorted(os.listdir(tmp_path / "queue" / "run1")) == [
            "claimed_2", "claimed_3", "claimed_4", "next_5"]

    def test_main_queue_timeout(self, tmp_path, clean_env, monkeypatch,
                                capsys):
        queue_class = totest.TaskQueue
        monkeypatch.setattr(totest, "TaskQueue", lambda *args: queue_class(
            *args, timeout=0, poll=0))
        assert totest.main(["--rank", "1", "--nranks", "2", "--ntasks", "3",
                            "--queue", str(tmp_path / "q"), "--log",
                            str(tmp_path / "t_{task_id}"), "--", "true"]) == 1
        assert "no task counter" in capsys.readouterr().err
        assert (tmp_path / "t_1").exists()


class TestStatistics:

    ALLOCATE = [sys.executable, "-c",
                "import sys; b = bytearray(int(sys.argv[1]) * 1024**2); "
                "sys.exit(int(sys.argv[2]))"]

    def test_run_task_usage(self, tmp_path):
        code, usage = totest.run_task(self.ALLOCATE + ["100", "0"], 0, "1", 1,
                                      log_file=str(tmp_path / "x.out"),
                                      return_usage=True)
        assert code == 0
        assert usage.ru_maxrss > 100 * 1024     # KB

    def test_main_writes_stats(self, tmp_path, clean_env):
        stats_dir = str(tmp_path / "stats")
        clean_env.setenv('PBS_JOBID', '55.server')
        assert totest.main(["--nranks", "1", "--ntasks", "2", "--stats",
                            stats_dir, "--log", str(tmp_path / "t_{task_id}"),
                            "--"] + self.ALLOCATE + ["{task_id}", "0"]) == 0
        lines = open(f"{stats_dir}/stats_55_rank0.csv").read().splitlines()
        assert lines[0].startswith("event,job_id,task_id")
        assert [line.split(",")[0] for line in lines[1:]] == \
            ["start", "end", "start", "end"]

    def test_main_stats_name(self, tmp_path, clean_env):
        # as in SLURM array tasks: one task, one file per task
        stats_dir = str(tmp_path / "stats")
        clean_env.setenv('SLURM_ARRAY_JOB_ID', '77')
        assert totest.main(["--nranks", "1", "--rank", "0", "--task-ids",
                            "3", "--stats", stats_dir, "--stats-name",
                            "task3", "--"] + self.ALLOCATE + ["1", "0"]) == 0
        lines = open(f"{stats_dir}/stats_77_task3.csv").read().splitlines()
        assert [line.split(",")[:3] for line in lines[1:]] == \
            [["start", "77", "3"], ["end", "77", "3"]]
