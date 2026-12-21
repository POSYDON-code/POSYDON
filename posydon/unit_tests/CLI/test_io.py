"""Unit tests of posydon/utils/CLI/io.py"""

__authors__ = [
    "Max Briel <max.briel@gmail.com>",
]

import json
import os
import textwrap
from unittest.mock import MagicMock

import pytest

# import the module which will be tested
import posydon.CLI.io as totest
from posydon.CLI.schedulers import get_scheduler
from posydon.utils.common_functions import convert_metallicity_to_string


# Write SLURM popsyn scripts as `posydon-popsyn setup` and `check` do
def write_slurm_array(metallicity, job_array_length, partition, email,
                      walltime, account, mem_per_cpu, max_concurrent_jobs,
                      exclude, path_to_posydon, path_to_posydon_data,
                      missing_indices=None):
    scheduler = get_scheduler('slurm', exclude=exclude)
    job = totest.popsyn_array_job(metallicity, job_array_length, walltime,
                                  mem_per_cpu, partition, account, email,
                                  max_concurrent_jobs, path_to_posydon,
                                  path_to_posydon_data,
                                  task_ids=missing_indices)
    str_met = convert_metallicity_to_string(metallicity)
    name = (totest.array_script_name if missing_indices is None
            else totest.rescue_script_name)
    scheduler.write(job, name(str_met, scheduler))


def write_slurm_rescue(metallicity, missing_indices, job_array_length,
                       **kwargs):
    write_slurm_array(metallicity, job_array_length,
                      missing_indices=missing_indices, **kwargs)


def write_slurm_merge(metallicity, partition, email, merge_walltime, account,
                      mem_per_cpu, path_to_posydon, path_to_posydon_data):
    scheduler = get_scheduler('slurm')
    job = totest.popsyn_merge_job(metallicity, merge_walltime, mem_per_cpu,
                                  partition, account, email, path_to_posydon,
                                  path_to_posydon_data)
    str_met = convert_metallicity_to_string(metallicity)
    scheduler.write(job, totest.merge_script_name(str_met, scheduler))


class TestOutputUtilityFunctions:
    """Test class for output utility functions."""

    def test_print_error(self, capsys):
        """Test print_error outputs red colored text."""
        test_message = "This is an error"
        totest.print_error(test_message)
        captured = capsys.readouterr()
        assert test_message in captured.out
        assert totest.COLOR_RED in captured.out
        assert totest.COLOR_RESET in captured.out

    def test_print_success(self, capsys):
        """Test print_success outputs green colored text."""
        test_message = "This is a success"
        totest.print_success(test_message)
        captured = capsys.readouterr()
        assert test_message in captured.out
        assert totest.COLOR_GREEN in captured.out
        assert totest.COLOR_RESET in captured.out

    def test_print_separator_line(self, capsys):
        """Test print_separator_line outputs dashes."""
        totest.print_separator_line()
        captured = capsys.readouterr()
        assert "-" * 80 in captured.out

    def test_print_separator_section(self, capsys):
        """Test print_separator_section outputs hashes."""
        totest.print_separator_section()
        captured = capsys.readouterr()
        assert "#" * 80 in captured.out

    def test_clear_previous_lines(self, capsys):
        """Test clear_previous_lines outputs ANSI codes."""
        num_lines = 3
        totest.clear_previous_lines(num_lines)
        captured = capsys.readouterr()
        # Check that ANSI escape codes are printed
        assert '\033[1A' in captured.out or '\033[K' in captured.out


class TestScriptCreation:
    """Test class for script creation functions."""

    def test_create_merge_script_text(self):
        """Test that create_merge_script_text returns valid Python code."""
        ini_file = "/path/to/test.ini"
        text = totest.create_merge_script_text(ini_file)

        # Check that the text contains essential imports and code
        assert "from posydon.popsyn.binarypopulation import BinaryPopulation" in text
        assert "binarypop_kwargs_from_ini" in text
        assert ini_file in text
        assert "synpop.combine_saved_files" in text
        assert "argparse" in text

    def test_create_run_script_text(self):
        """Test that create_run_script_text returns valid Python code."""
        ini_file = "/path/to/test.ini"
        text = totest.create_run_script_text(ini_file)

        # Check that the text contains essential imports and code
        assert "from posydon.popsyn.binarypopulation import BinaryPopulation" in text
        assert "from posydon.binary_evol.simulationproperties import SimulationProperties" in text
        assert ini_file in text
        assert "synpop.evolve()" in text

    def test_create_run_script(self, tmp_path):
        """Test that create_run_script creates a file."""
        # Create a temporary ini file
        ini_file = tmp_path / "test.ini"
        ini_file.write_text("[test]")

        # Change to temp directory to create the script there
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            totest.create_run_script(str(ini_file))

            # Check that the file was created
            assert os.path.exists("run_metallicity.py")

            # Check file content
            with open("run_metallicity.py", "r") as f:
                content = f.read()
                assert str(ini_file) in content
        finally:
            os.chdir(original_dir)

    def test_create_merge_script(self, tmp_path):
        """Test that create_merge_script creates a file."""
        # Create a temporary ini file
        ini_file = tmp_path / "test.ini"
        ini_file.write_text("[test]")

        # Change to temp directory
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            totest.create_merge_script(str(ini_file))

            # Check that the file was created
            assert os.path.exists("merge_metallicity.py")

            # Check file content
            with open("merge_metallicity.py", "r") as f:
                content = f.read()
                assert str(ini_file) in content
        finally:
            os.chdir(original_dir)

    def test_create_python_scripts(self, tmp_path, capsys):
        """Test that create_python_scripts creates both run and merge scripts."""
        # Create a temporary ini file
        ini_file = tmp_path / "test.ini"
        ini_file.write_text("[test]")

        # Change to temp directory
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            totest.create_python_scripts(str(ini_file))

            # Check that both files were created
            assert os.path.exists("run_metallicity.py")
            assert os.path.exists("merge_metallicity.py")

            # Check console output
            captured = capsys.readouterr()
            assert "Created run script and merge script" in captured.out
        finally:
            os.chdir(original_dir)


class TestSlurmScriptCreation:
    """Test the SLURM scripts of posydon-popsyn."""

    def test_slurm_array(self, tmp_path):
        """Test that the SLURM array script creates a SLURM array script."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            job_array_length = 10
            partition = "normal"
            email = "test@example.com"
            walltime = "24:00:00"
            account = "test_account"
            mem_per_cpu = "4G"
            path_to_posydon = "/path/to/posydon"
            path_to_posydon_data = "/path/to/data"

            write_slurm_array(
                metallicity, job_array_length, partition, email,
                walltime, account, mem_per_cpu,
                max_concurrent_jobs=None, exclude=None,
                path_to_posydon=path_to_posydon,
                path_to_posydon_data=path_to_posydon_data
            )

            # Check that the file was created
            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_slurm_array.slurm"
            assert os.path.exists(filename)

            # Check file content
            with open(filename, "r") as f:
                content = f.read()
                assert "#!/bin/bash" in content
                assert f"#SBATCH --array=0-{job_array_length-1}" in content
                assert f"#SBATCH --partition={partition}" in content
                assert f"#SBATCH --mail-user={email}" in content
                assert f"#SBATCH --time={walltime}" in content
                assert f"#SBATCH --mem-per-cpu={mem_per_cpu}" in content
                assert f"#SBATCH --account={account}" in content
                assert f"export PATH_TO_POSYDON={path_to_posydon}" in content
                assert "srun python ./run_metallicity.py" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_array_minimal(self, tmp_path):
        """Test the SLURM array script with minimal options (no email, partition, account)."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            job_array_length = 5

            write_slurm_array(
                metallicity, job_array_length,
                partition=None, email=None,
                walltime="12:00:00", account=None,
                mem_per_cpu="2G",
                max_concurrent_jobs=None, exclude=None,
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )
            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_slurm_array.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                assert "#SBATCH --partition" not in content
                assert "#SBATCH --mail-user" not in content
                assert "#SBATCH --account" not in content
        finally:
            os.chdir(original_dir)

    def test_slurm_array_with_max_concurrent_jobs(self, tmp_path):
        """Test the SLURM array script with max_concurrent_jobs set."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            job_array_length = 10
            max_concurrent_jobs = 5

            write_slurm_array(
                metallicity, job_array_length,
                partition=None, email=None,
                walltime="24:00:00", account=None,
                mem_per_cpu="4G",
                max_concurrent_jobs=max_concurrent_jobs,
                exclude=None,
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )
            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_slurm_array.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                # Array should include the %N max concurrent jobs specifier
                assert f"#SBATCH --array=0-{job_array_length - 1}%{max_concurrent_jobs}" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_array_with_exclude(self, tmp_path):
        """Test the SLURM array script with exclude set."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            job_array_length = 10
            exclude = "node01,node02"

            write_slurm_array(
                metallicity, job_array_length,
                partition=None, email=None,
                walltime="24:00:00", account=None,
                mem_per_cpu="4G",
                max_concurrent_jobs=None,
                exclude=exclude,
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )
            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_slurm_array.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                assert f"#SBATCH --exclude={exclude}" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_merge(self, tmp_path):
        """Test that the SLURM merge script creates a merge SLURM script."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            partition = "normal"
            email = "test@example.com"
            merge_walltime = "12:00:00"
            account = "test_account"
            mem_per_cpu = "8G"
            path_to_posydon = "/path/to/posydon"
            path_to_posydon_data = "/path/to/data"

            write_slurm_merge(
                metallicity, partition, email,
                merge_walltime, account, mem_per_cpu,
                path_to_posydon, path_to_posydon_data
            )

            # Check that the file was created
            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_merge_popsyn.slurm"
            assert os.path.exists(filename)

            # Check file content
            with open(filename, "r") as f:
                content = f.read()
                assert "#!/bin/bash" in content
                assert f"#SBATCH --job-name={str_met}_Zsun_merge" in content
                assert f"#SBATCH --time={merge_walltime}" in content
                assert "srun python ./merge_metallicity.py" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_merge_debug_partition(self, tmp_path):
        """Test that debug-cpu partition overrides walltime."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            write_slurm_merge(
                metallicity=metallicity,
                partition="debug-cpu",
                email=None,
                merge_walltime="24:00:00",  # This should be overridden
                account=None,
                mem_per_cpu="4G",
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )

            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_merge_popsyn.slurm"
            with open(filename, "r") as f:
                content = f.read()
                # Check that walltime was overridden to 14 minutes
                assert "#SBATCH --time=00:14:00" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_merge_minimal(self, tmp_path):
        """Test the SLURM merge script with no optional parameters to cover empty optional_section branch."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            write_slurm_merge(
                metallicity=metallicity,
                partition=None,  # No partition
                email=None,       # No email
                merge_walltime="12:00:00",
                account=None,     # No account
                mem_per_cpu="4G",
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )

            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_merge_popsyn.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                # Verify no optional directives are present
                assert "#SBATCH --partition" not in content
                assert "#SBATCH --account" not in content
                assert "#SBATCH --mail-user" not in content
                # But required directives should be there
                assert "#SBATCH --job-name" in content
                assert "#SBATCH --time=12:00:00" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_rescue(self, tmp_path):
        """Test that the SLURM rescue script creates a rescue script."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            missing_indices = [1, 3, 5, 7]
            job_array_length = 10

            write_slurm_rescue(
                metallicity=metallicity,
                missing_indices=missing_indices,
                job_array_length=job_array_length,
                partition="normal",
                email="test@example.com",
                walltime="20:00:00",
                account="test_account",
                mem_per_cpu="4G",
                max_concurrent_jobs=None,
                exclude=None,
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )

            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_rescue.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                assert "#SBATCH --array=1,3,5,7" in content
                assert f"#SBATCH --job-name={str_met}_popsyn_rescue" in content
                assert f"export SLURM_ARRAY_TASK_COUNT={job_array_length}" in content
                assert "export SLURM_ARRAY_TASK_MIN=0" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_rescue_minimal(self, tmp_path):
        """Test the SLURM rescue script with no optional parameters to cover empty optional_section branch."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            missing_indices = [2, 4]
            job_array_length = 10

            write_slurm_rescue(
                metallicity=metallicity,
                missing_indices=missing_indices,
                job_array_length=job_array_length,
                partition=None,   # No partition
                email=None,       # No email
                walltime="20:00:00",
                account=None,     # No account
                mem_per_cpu="4G",
                max_concurrent_jobs=None,
                exclude=None,
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )

            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_rescue.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                # Verify no optional directives are present
                assert "#SBATCH --partition" not in content
                assert "#SBATCH --account" not in content
                assert "#SBATCH --mail-user" not in content
                # But required directives should be there
                assert "#SBATCH --array=2,4" in content
                assert "#SBATCH --job-name=1e+00_popsyn_rescue" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_rescue_with_max_concurrent_jobs(self, tmp_path):
        """Test the SLURM rescue script with max_concurrent_jobs set."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            missing_indices = [1, 3]
            job_array_length = 10
            max_concurrent_jobs = 4

            write_slurm_rescue(
                metallicity=metallicity,
                missing_indices=missing_indices,
                job_array_length=job_array_length,
                partition=None,
                email=None,
                walltime="20:00:00",
                account=None,
                mem_per_cpu="4G",
                max_concurrent_jobs=max_concurrent_jobs,
                exclude=None,
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )

            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_rescue.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                assert f"#SBATCH --array=1,3%{max_concurrent_jobs}" in content
        finally:
            os.chdir(original_dir)

    def test_slurm_rescue_with_exclude(self, tmp_path):
        """Test the SLURM rescue script with exclude set."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicity = 1.0
            missing_indices = [2, 4]
            job_array_length = 10
            exclude = "node01,node02"

            write_slurm_rescue(
                metallicity=metallicity,
                missing_indices=missing_indices,
                job_array_length=job_array_length,
                partition=None,
                email=None,
                walltime="20:00:00",
                account=None,
                mem_per_cpu="4G",
                max_concurrent_jobs=None,
                exclude=exclude,
                path_to_posydon="/posydon",
                path_to_posydon_data="/data"
            )

            str_met = convert_metallicity_to_string(metallicity)
            filename = f"{str_met}_Zsun_rescue.slurm"
            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                assert f"#SBATCH --exclude={exclude}" in content
        finally:
            os.chdir(original_dir)

    def test_create_bash_submit_script(self, tmp_path):
        """Test that create_bash_submit_script creates a submission script."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            metallicities = [0.01, 1.0, 2.0]
            filename = "test_submit.sh"

            totest.create_bash_submit_script(filename, metallicities)

            assert os.path.exists(filename)

            with open(filename, "r") as f:
                content = f.read()
                assert "#!/bin/bash" in content
                # Check that scripts for each metallicity are referenced
                assert "1e+00_Zsun_slurm_array.slurm" in content
                assert "1e-02_Zsun_slurm_array.slurm" in content
                assert "2e+00_Zsun_slurm_array.slurm" in content
                assert "sbatch --parsable" in content
                assert "--dependency=afterok" in content
        finally:
            os.chdir(original_dir)

    def test_create_bash_submit_rescue_script(self, tmp_path):
        """Test that create_bash_submit_rescue_script creates a rescue submission script."""
        original_dir = os.getcwd()
        os.chdir(tmp_path)

        try:
            rescue_scripts = [
                str(tmp_path / "1e+00_Zsun_rescue.slurm"),
                str(tmp_path / "1e-02_Zsun_rescue.slurm")
            ]

            # Create dummy rescue script files
            for script in rescue_scripts:
                with open(script, "w") as f:
                    f.write("#!/bin/bash\n")

            result = totest.create_bash_submit_rescue_script(str(tmp_path), rescue_scripts)

            resubmit_file = tmp_path / "resubmit_slurm.sh"
            assert os.path.exists(resubmit_file)
            assert result == str(resubmit_file)

            with open(resubmit_file, "r") as f:
                content = f.read()
                assert "#!/bin/bash" in content
                assert "1e+00_Zsun_rescue.slurm" in content
                assert "1e-02_Zsun_rescue.slurm" in content
                assert "1e+00_Zsun_merge_popsyn.slurm" in content
                assert "1e-02_Zsun_merge_popsyn.slurm" in content
        finally:
            os.chdir(original_dir)


class TestRescueScriptFunctions:
    """Test class for rescue script generation functions."""

    @pytest.fixture
    def mock_args(self):
        """Create mock arguments."""
        args = MagicMock()
        args.run_folder = "/test/run_folder"
        args.n_tasks = 10
        args.walltime = "24:00:00"
        args.mem_per_cpu = "4G"
        args.partition = "normal"
        args.account = "test_account"
        args.email = "test@example.com"
        args.max_concurrent_jobs = None
        args.exclude = None
        return args

    @pytest.fixture
    def mock_batch_status(self):
        """Create mock batch status."""
        return {
            'metallicity': 1.0,
            'missing_indices': [1, 2, 5],
            'status': 'incomplete'
        }

    def test_create_batch_rescue_script_no_missing_indices(self, mock_args):
        """Test that create_batch_rescue_script raises error when no missing indices."""
        batch_status = {'metallicity': 1.0, 'missing_indices': []}

        with pytest.raises(ValueError, match="No missing indices found"):
            totest.create_batch_rescue_script(mock_args, batch_status)

    def test_create_batch_rescue_script(self, tmp_path, mock_args, mock_batch_status):
        """Test that create_batch_rescue_script generates a rescue script."""
        # Setup temporary directory structure
        run_folder = tmp_path / "run"
        run_folder.mkdir()
        mock_args.run_folder = str(run_folder)


        # Create a mock SLURM array script
        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            #SBATCH --partition=normal
            #SBATCH --account=test_account
            #SBATCH --mail-user=test@example.com
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(mock_args, mock_batch_status)

            # Check that rescue script was created
            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            assert rescue_script.exists()
            assert result == str(rescue_script)

            # Verify content
            content = rescue_script.read_text()
            assert "#SBATCH --array=1,2,5" in content
            assert "#SBATCH --job-name=1e+00_popsyn_rescue" in content
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_with_overrides(self, tmp_path, mock_batch_status):
        """Test that create_batch_rescue_script properly overrides parameters from args."""
        # Setup
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        # Create args with override parameters
        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = "48:00:00"       # Override walltime
        args.mem_per_cpu = "8G"          # Override memory
        args.partition = "special"       # Override partition
        args.account = "new_account"     # Override account
        args.email = "new@example.com"   # Override email

        # Create a mock SLURM array script with different values
        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            #SBATCH --partition=old_partition
            #SBATCH --account=old_account
            #SBATCH --mail-user=old@example.com
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            # Verify that the rescue script uses the overridden values
            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            content = rescue_script.read_text()

            # Check overridden values
            assert "#SBATCH --time=48:00:00" in content
            assert "#SBATCH --mem-per-cpu=8G" in content
            assert "#SBATCH --partition=special" in content
            assert "#SBATCH --account=new_account" in content
            assert "#SBATCH --mail-user=new@example.com" in content
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_partial_overrides(self, tmp_path, mock_batch_status):
        """Test create_batch_rescue_script with only some parameters overridden (None values)."""
        # Setup
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        # Create args with only some override parameters (others are None)
        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = None       # Don't override
        args.mem_per_cpu = "16G"   # Override this one
        args.partition = None      # Don't override
        args.account = None        # Don't override
        args.email = None          # Don't override
        args.max_concurrent_jobs = None  # Don't override
        args.exclude = None              # Don't override

        # Create a mock SLURM array script
        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            #SBATCH --partition=original_partition
            #SBATCH --account=original_account
            #SBATCH --mail-user=original@example.com
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            # Verify mixed values (some from original, some overridden)
            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            content = rescue_script.read_text()

            # Original values should be preserved
            assert "#SBATCH --time=24:00:00" in content
            assert "#SBATCH --partition=original_partition" in content
            assert "#SBATCH --account=original_account" in content
            assert "#SBATCH --mail-user=original@example.com" in content

            # Overridden value
            assert "#SBATCH --mem-per-cpu=16G" in content
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_no_overrides(self, tmp_path, mock_batch_status):
        """Test create_batch_rescue_script when all args are None (no overrides)."""
        # Setup
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        # Create args with all None override parameters
        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = None       # Don't override
        args.mem_per_cpu = None    # Don't override
        args.partition = None      # Don't override
        args.account = None        # Don't override
        args.email = None          # Don't override
        args.max_concurrent_jobs = None  # Don't override
        args.exclude = None              # Don't override

        # Create a mock SLURM array script
        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            #SBATCH --partition=original_partition
            #SBATCH --account=original_account
            #SBATCH --mail-user=original@example.com
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            # Verify all values come from original script (no overrides)
            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            content = rescue_script.read_text()

            # All values should be from original script
            assert "#SBATCH --time=24:00:00" in content
            assert "#SBATCH --mem-per-cpu=4G" in content
            assert "#SBATCH --partition=original_partition" in content
            assert "#SBATCH --account=original_account" in content
            assert "#SBATCH --mail-user=original@example.com" in content
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_array_without_dash(self, tmp_path, mock_batch_status):
        """Test create_batch_rescue_script when array line doesn't contain dash (line 496->493 branch)."""
        # Setup
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = None
        args.mem_per_cpu = None
        args.partition = None
        args.account = None
        args.email = None
        args.max_concurrent_jobs = None
        args.exclude = None

        # Create a mock SLURM array script with array format that doesn't have a dash
        # (e.g., just a single number or comma-separated list)
        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=5
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            # This should work but job_array_length will be None since no dash in array
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            # Verify script was still created
            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            assert rescue_script.exists()
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_with_exclude_in_slurm(self, tmp_path, mock_batch_status):
        """Test create_batch_rescue_script parses --exclude from existing SLURM script."""
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = None
        args.mem_per_cpu = None
        args.partition = None
        args.account = None
        args.email = None
        args.max_concurrent_jobs = None
        args.exclude = None

        # SLURM script with --exclude= directive
        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            #SBATCH --exclude=node01,node02
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            content = rescue_script.read_text()
            # Verify exclude was parsed from SLURM and passed to rescue script
            assert "#SBATCH --exclude=node01,node02" in content
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_with_max_concurrent_in_slurm(
        self, tmp_path, mock_batch_status
    ):
        """Test create_batch_rescue_script parses % (max concurrent) from SLURM array."""
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = None
        args.mem_per_cpu = None
        args.partition = None
        args.account = None
        args.email = None
        args.max_concurrent_jobs = None
        args.exclude = None

        # SLURM script with %N in array (max concurrent jobs)
        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9%5
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            content = rescue_script.read_text()
            # Verify max_concurrent_jobs was parsed from SLURM and included in rescue script
            assert "%5" in content
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_with_max_concurrent_arg(
        self, tmp_path, mock_batch_status
    ):
        """Test create_batch_rescue_script with max_concurrent_jobs override from args."""
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = None
        args.mem_per_cpu = None
        args.partition = None
        args.account = None
        args.email = None
        args.max_concurrent_jobs = 3
        args.exclude = None

        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            content = rescue_script.read_text()
            # Verify max_concurrent_jobs from args is used in rescue script
            assert "%3" in content
        finally:
            os.chdir(original_dir)

    def test_create_batch_rescue_script_with_exclude_arg(
        self, tmp_path, mock_batch_status
    ):
        """Test create_batch_rescue_script with exclude override from args."""
        run_folder = tmp_path / "run"
        run_folder.mkdir()

        args = MagicMock()
        args.run_folder = str(run_folder)
        args.walltime = None
        args.mem_per_cpu = None
        args.partition = None
        args.account = None
        args.email = None
        args.max_concurrent_jobs = None
        args.exclude = "badnode01"

        slurm_script = run_folder / "1e+00_Zsun_slurm_array.slurm"
        slurm_content = textwrap.dedent("""\
            #!/bin/bash
            #SBATCH --array=0-9
            #SBATCH --time=24:00:00
            #SBATCH --mem-per-cpu=4G
            export PATH_TO_POSYDON=/path/to/posydon
            export PATH_TO_POSYDON_DATA=/path/to/data
            srun python ./run_metallicity.py 1.0
        """)
        slurm_script.write_text(slurm_content)

        original_dir = os.getcwd()
        os.chdir(run_folder)

        try:
            result = totest.create_batch_rescue_script(args, mock_batch_status)

            rescue_script = run_folder / "1e+00_Zsun_rescue.slurm"
            content = rescue_script.read_text()
            # Verify exclude from args is used in rescue script
            assert "#SBATCH --exclude=badnode01" in content
        finally:
            os.chdir(original_dir)


class TestSchedulerIndependentFunctions:
    """Tests of the scheduler independent job creation."""

    @pytest.fixture
    def setup_args(self):
        """Arguments of `posydon-popsyn setup`."""
        args = MagicMock()
        args.n_tasks = 10
        args.walltime = "10:00:00"
        args.merge_walltime = "01:00:00"
        args.mem_per_cpu = "8G"
        args.partition = "part"
        args.account = "acc"
        args.email = "me@x.edu"
        args.max_concurrent_jobs = None
        args.exclude = None
        args.scheduler = 'slurm'
        args.scheduler_option = ["exclude=n1"]
        return args

    def test_script_names(self):
        scheduler = get_scheduler('slurm')
        assert totest.array_script_name("1e+00", scheduler) == \
            "1e+00_Zsun_slurm_array.slurm"
        assert totest.merge_script_name("1e+00", scheduler) == \
            "1e+00_Zsun_merge_popsyn.slurm"
        assert totest.rescue_script_name("1e+00", scheduler) == \
            "1e+00_Zsun_rescue.slurm"
        assert totest.submit_script_name(scheduler) == "slurm_submit.sh"
        assert totest.resubmit_script_name(scheduler) == "resubmit_slurm.sh"

    def test_scheduler_from_args(self, setup_args):
        scheduler = totest.scheduler_from_args(setup_args)
        assert scheduler.name == 'slurm'
        assert scheduler.settings['exclude'] == 'n1'
        setup_args.exclude = "n2"
        assert totest.scheduler_from_args(setup_args).settings['exclude'] \
            == 'n2'
        # MagicMock attributes are ignored
        assert totest.scheduler_from_args(MagicMock()).given_options() == {}

    def test_create_job_scripts_and_settings(self, setup_args, tmp_path,
                                             monkeypatch):
        monkeypatch.chdir(tmp_path)
        scheduler = totest.scheduler_from_args(setup_args)
        array_script, merge_script = totest.create_job_scripts(
            1.0, setup_args, scheduler, path_to_posydon="/p",
            path_to_posydon_data="/d")
        content = open(array_script).read()
        assert "#SBATCH --array=0-9" in content
        assert "#SBATCH --exclude=n1" in content
        assert "srun python ./run_metallicity.py 1.0" in content
        assert "srun python ./merge_metallicity.py 1.0" in \
            open(merge_script).read()
        # default POSYDON_DATA path
        totest.create_job_scripts(0.1, setup_args, scheduler)
        assert os.path.exists("1e-01_Zsun_slurm_array.slurm")

        path = totest.write_run_settings(setup_args, scheduler,
                                         path_to_posydon="/p")
        settings = totest.read_run_settings(str(tmp_path))
        assert path == os.path.join('.', totest.RUN_SETTINGS_FILE)
        assert settings['scheduler'] == 'slurm'
        assert settings['scheduler_options'] == {'exclude': 'n1'}
        assert settings['n_tasks'] == 10
        assert settings['max_concurrent_jobs'] is None
        assert settings['path_to_posydon'] == "/p"
        assert totest.read_run_settings(str(tmp_path / "nothing")) is None

    def test_scheduler_for_run(self, setup_args):
        args = MagicMock()
        settings = {'scheduler': 'slurm', 'scheduler_options':
                    {'exclude': 'n1'}}
        assert totest.scheduler_for_run(args).name == 'slurm'
        scheduler = totest.scheduler_for_run(args, settings)
        assert scheduler.settings['exclude'] == 'n1'
        args.scheduler = 'slurm'
        args.scheduler_option = ["exclude=n9"]
        assert totest.scheduler_for_run(args, settings).settings['exclude'] \
            == 'n9'

    def test_rescue_from_settings_file(self, setup_args, tmp_path,
                                       monkeypatch):
        monkeypatch.chdir(tmp_path)
        scheduler = totest.scheduler_from_args(setup_args)
        totest.write_run_settings(setup_args, scheduler, path_to_posydon="/p",
                                  path_to_posydon_data="/d")
        args = MagicMock()
        args.run_folder = str(tmp_path)
        args.walltime = "02:00:00"
        for name in ['mem_per_cpu', 'partition', 'account', 'email',
                     'max_concurrent_jobs', 'exclude']:
            setattr(args, name, None)
        result = totest.create_batch_rescue_script(
            args, {'metallicity': 1.0, 'missing_indices': {4, 2}})
        content = open(result).read()
        assert "#SBATCH --array=2,4" in content
        assert "#SBATCH --time=02:00:00" in content
        assert "#SBATCH --mem-per-cpu=8G" in content
        assert "#SBATCH --exclude=n1" in content
        assert "export SLURM_ARRAY_TASK_COUNT=10" in content
        assert "export PATH_TO_POSYDON=/p" in content

    def test_resubmit_script_with_scheduler(self, tmp_path):
        result = totest.create_bash_submit_rescue_script(
            str(tmp_path), [str(tmp_path / "1e+00_Zsun_rescue.slurm")],
            scheduler=get_scheduler('slurm'))
        assert "resubmit=$(sbatch --parsable 1e+00_Zsun_rescue.slurm)" in \
            open(result).read()


class TestPBSPopulationRun:
    """A population run with the PBS scheduler."""

    @pytest.fixture
    def args(self):
        args = MagicMock()
        args.n_tasks = 50
        args.walltime = "12:00:00"
        args.merge_walltime = "01:00:00"
        args.mem_per_cpu = "9G"
        args.partition = "workq"
        args.account = "SkAI"
        args.email = None
        args.max_concurrent_jobs = None
        args.exclude = None
        args.scheduler = 'pbs'
        args.scheduler_option = ["site=crux"]
        return args

    def test_setup_and_rescue(self, args, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        scheduler = totest.scheduler_from_args(args)
        array_script, merge_script = totest.create_job_scripts(
            1.0, args, scheduler, path_to_posydon="/p",
            path_to_posydon_data="/d")
        assert array_script == "1e+00_Zsun_pbs_array.pbs"
        content = open(array_script).read()
        assert "#PBS -l select=2:system=crux" in content
        assert "#PBS -l filesystems=home:eagle" in content
        assert "--nranks 50 --ntasks 50 --task-count 50" in content
        assert "python ./merge_metallicity.py 1.0" in open(merge_script).read()
        totest.write_run_settings(args, scheduler, path_to_posydon="/p",
                                  path_to_posydon_data="/d")
        totest.create_bash_submit_script("pbs_submit.sh", [1.0],
                                         scheduler=scheduler)
        assert ("merge=$(qsub -W depend=afterok:${array} "
                "1e+00_Zsun_merge_popsyn.pbs)") in open("pbs_submit.sh").read()

        rescue_args = MagicMock()
        rescue_args.run_folder = str(tmp_path)
        for name in ['walltime', 'mem_per_cpu', 'partition', 'account',
                     'email', 'max_concurrent_jobs']:
            setattr(rescue_args, name, None)
        rescue_args.exclude = "n1"
        with pytest.warns(Warning, match="'exclude' is not supported"):
            rescue = totest.create_batch_rescue_script(
                rescue_args, {'metallicity': 1.0, 'missing_indices': [23, 7]})
        assert rescue == str(tmp_path / "1e+00_Zsun_rescue.pbs")
        content = open(rescue).read()
        assert "#PBS -l filesystems=home:eagle" in content
        assert "--nranks 2 --task-ids 7,23 --task-count 50" in content
        resubmit = totest.create_bash_submit_rescue_script(
            str(tmp_path), [rescue], scheduler=scheduler)
        assert resubmit.endswith("resubmit_pbs.sh")

    def test_rescue_with_another_scheduler(self, args, tmp_path, monkeypatch):
        # set up for SLURM, rescued with PBS: the resubmit script chains the
        # PBS merge job, so it is written too
        monkeypatch.chdir(tmp_path)
        args.scheduler = 'slurm'
        args.scheduler_option = None
        slurm = totest.scheduler_from_args(args)
        totest.create_job_scripts(1.0, args, slurm, path_to_posydon="/p",
                                  path_to_posydon_data="/d")
        totest.write_run_settings(args, slurm, path_to_posydon="/p",
                                  path_to_posydon_data="/d")
        rescue_args = MagicMock()
        rescue_args.run_folder = str(tmp_path)
        for name in ['walltime', 'mem_per_cpu', 'partition', 'account',
                     'email', 'max_concurrent_jobs', 'exclude']:
            setattr(rescue_args, name, None)
        rescue_args.scheduler = 'pbs'
        rescue_args.scheduler_option = ["site=crux"]
        rescue_args.partition = "workq-route"
        rescue_args.merge_walltime = "00:30:00"
        monkeypatch.setattr(totest, "PATH_TO_POSYDON", "/crux/POSYDON")
        monkeypatch.setattr(totest, "PATH_TO_POSYDON_DATA",
                            "/crux/data/POSYDON_data")
        rescue = totest.create_batch_rescue_script(
            rescue_args, {'metallicity': 1.0, 'missing_indices': [3]})
        assert rescue.endswith("1e+00_Zsun_rescue.pbs")
        merge = tmp_path / "1e+00_Zsun_merge_popsyn.pbs"
        content = merge.read_text()
        assert "#PBS -l walltime=00:30:00" in content
        assert "#PBS -l select=1:system=crux" in content
        assert "#PBS -q workq-route" in content
        # the run moved: the jobs use the paths on the new system
        for script in (rescue, str(merge)):
            text = open(script).read()
            assert "export PATH_TO_POSYDON=/crux/POSYDON" in text
            assert "export PATH_TO_POSYDON_DATA=/crux/data" in text
        # ... which are saved with the new scheduler; the old settings kept
        settings = totest.read_run_settings(str(tmp_path))
        assert (settings['scheduler'], settings['partition'],
                settings['path_to_posydon']) == \
            ('pbs', 'workq-route', '/crux/POSYDON')
        assert settings['scheduler_options']['site'] == 'crux'
        old = json.load(open(tmp_path / "popsyn_jobs.slurm.json"))
        assert (old['scheduler'], old['path_to_posydon']) == ('slurm', '/p')
        # a later check needs no override
        rescue_args.scheduler = None
        rescue_args.scheduler_option = None
        rescue_args.partition = None
        rescue_args.merge_walltime = None
        assert totest.settings_for_check(
            rescue_args, str(tmp_path), "1e+00")[1].name == 'pbs'
        # an existing merge script is kept
        merge.write_text("kept")
        assert totest.ensure_merge_script(
            str(tmp_path), 1.0, totest.get_scheduler('pbs', site='crux')) \
            == str(merge)
        assert merge.read_text() == "kept"

    def test_move_older_run(self, tmp_path, monkeypatch):
        # a run without settings file (older version) moves to PBS
        monkeypatch.chdir(tmp_path)
        with open("1e+00_Zsun_slurm_array.slurm", "w") as f:
            f.write("#SBATCH --array=0-9\n#SBATCH --time=03:00:00\n"
                    "export PATH_TO_POSYDON=/quest/POSYDON\n")
        settings = totest._legacy_slurm_settings(".", "1e+00")
        new = totest.move_run(".", settings,
                              totest.get_scheduler('pbs', site='crux'),
                              path_to_posydon="/a", path_to_posydon_data="/b")
        assert (new['scheduler'], new['n_tasks'], new['path_to_posydon'],
                new['path_to_posydon_data']) == ('pbs', 10, '/a', '/b')
        assert totest.read_run_settings(".") == new
        assert not os.path.exists("popsyn_jobs.slurm.json")

    def test_ensure_merge_script_settings(self, args, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        pbs = totest.get_scheduler('pbs', site='crux')
        # settings read from the run folder
        args.scheduler = 'slurm'
        args.scheduler_option = None
        totest.write_run_settings(args, totest.scheduler_from_args(args),
                                  path_to_posydon="/p",
                                  path_to_posydon_data="/d")
        path = totest.ensure_merge_script(str(tmp_path), 1.0, pbs)
        assert "walltime=01:00:00" in open(path).read()
        # an older run without settings: from its SLURM array script, with
        # the array's walltime (the merge walltime is unknown)
        os.remove(path)
        os.remove(totest.RUN_SETTINGS_FILE)
        with open("1e+00_Zsun_slurm_array.slurm", "w") as f:
            f.write("#SBATCH --array=0-9\n#SBATCH --time=03:00:00\n"
                    "#SBATCH --mem-per-cpu=4G\n#SBATCH --account=acc\n")
        path = totest.ensure_merge_script(str(tmp_path), 1.0, pbs)
        assert "walltime=03:00:00" in open(path).read()
