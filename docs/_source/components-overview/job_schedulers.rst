.. _job_schedulers:

##############
Job schedulers
##############

POSYDON's command line tools write job scripts for a cluster's job scheduler:
``posydon-popsyn`` for population synthesis, ``posydon-setup-grid`` for MESA
grids and ``posydon-setup-pipeline`` for post-processing. Two schedulers are
supported:

- ``slurm``: SLURM (``sbatch``). This is the default.
- ``pbs``: PBS Pro (``qsub``).

The tools describe their jobs independently of the scheduler, so switching
schedulers is a single setting:

.. list-table::
   :header-rows: 1
   :widths: 25 40 35

   * - Tool
     - Select the scheduler
     - Scheduler options
   * - ``posydon-popsyn setup``
     - ``--scheduler pbs``
     - ``--scheduler_option KEY=VALUE`` (repeatable)
   * - ``posydon-setup-grid``
     - ``--submission-type pbs``
     - keys in the ``[slurm]``/``[pbs]``/``[scheduler]`` ini section
   * - ``posydon-setup-pipeline``
     - ``SCHEDULER = 'pbs'`` in ``[account]``
     - upper case keys in ``[account]``, e.g. ``SELECT``

The general job settings (account, queue/partition, walltime, email) keep
their usual names for every scheduler. Generated files use the scheduler's
extension, e.g. ``step_1.slurm`` or ``step_1.pbs``, and the submission
scripts (``slurm_submit.sh``/``pbs_submit.sh``, ``run_grid.sh`` and
``run_pipeline.sh``) chain the jobs with the scheduler's dependencies. They
stop with an error message as soon as a submission fails, so no job is
submitted without the jobs it depends on.

``posydon-popsyn setup`` saves the job settings of a run in
``popsyn_jobs.json``. ``posydon-popsyn check`` uses this file to create rescue
jobs for the same scheduler. Arguments given to ``check`` override the saved
settings.

A run can be continued on another system, e.g. set up on a SLURM cluster and
rescued on a PBS cluster:

.. code-block:: bash

    posydon-popsyn check <run folder> --scheduler pbs \
        --scheduler_option cores_per_node=<cores> --scheduler_option memory_per_node=<memory> \
        --partition <queue> --account <project>

With a scheduler other than the run's, ``check`` treats the run as moved: its
rescue and merge jobs are written for the new scheduler with the paths of the
current POSYDON installation (``PATH_TO_POSYDON``, ``PATH_TO_POSYDON_DATA``),
and ``popsyn_jobs.json`` is updated with them and the settings given to
``check``, so later checks need no ``--scheduler``. The previous settings are
kept in ``popsyn_jobs.<old scheduler>.json``, and the scripts of the old
scheduler are left as they are.


SLURM
=====

Each array task is a SLURM array task, started with ``srun``.

.. list-table:: SLURM options
   :header-rows: 1
   :widths: 25 75

   * - Option
     - Description
   * - ``exclude``
     - Comma separated list of nodes to exclude. For ``posydon-popsyn`` this
       is also available as ``--exclude``.
   * - ``launcher``
     - Command prefix starting a task (default: ``srun``).
   * - ``rerunnable``
     - Write ``--requeue`` (``True``) or ``--no-requeue`` (``False``); not
       set by default, so the cluster's default applies. SLURM requeues the
       array tasks that were killed (e.g. preempted), not the whole array;
       a requeued task starts from the beginning.
   * - ``task_stats``
     - Directory in which the start, end, exit code, CPU time and peak
       memory of every array task are recorded, as for PBS (see
       :ref:`task_stats`). Off by default.


PBS
===

Many PBS sites schedule **whole nodes**: jobs never share a node, and only a
few jobs per project may be queued or running. POSYDON's jobs are mostly
arrays of small tasks (e.g. single-core population synthesis batches). One
PBS job per task would occupy a full node for every task, so POSYDON *packs*
array tasks onto nodes instead:

- One PBS job requests
  :math:`\lceil N_\mathrm{tasks}/\mathrm{tasks\_per\_node} \rceil` nodes, or
  at most ``max_nodes``.
- ``mpiexec`` starts the POSYDON task runner
  (``python -m posydon.CLI.schedulers.task_runner``) in each slot.
- Each runner runs the same command a SLURM array task would run, once for
  each array index assigned to it. It sets ``POSYDON_ARRAY_TASK_ID``,
  ``POSYDON_ARRAY_TASK_COUNT``, ``POSYDON_ARRAY_TASK_MIN`` and
  ``POSYDON_ARRAY_JOB_ID``, and writes one log file per task, as on SLURM.
  Tasks get no input (``stdin`` is ``/dev/null``), so a task asking a
  question fails at once instead of waiting until the walltime.
- If there are more tasks than slots, a slot that becomes free takes the
  next task that no other slot has taken yet (a work queue). All slots stay
  busy until the tasks run out, even if the tasks' run times differ a lot,
  as for MESA runs. Choose the walltime accordingly (see
  :ref:`large_grids`).
- The slots are spread evenly over the cores of a node, e.g. 32
  single-core tasks on a 128-core node get 4 cores each, so all sockets of
  a node (and their memory) are used.
- The job fails if any task failed. This means jobs depending on it with
  ``afterok`` (e.g. the merge job of a population) only start when all tasks
  succeeded. A failed task doesn't stop the others, though: the runners end
  with exit code 0 (a non-zero code would make ``mpiexec`` stop all other
  slots and their running tasks) and list their failed tasks in
  ``<queue_dir>/<job ID>_<start time>.failed/``. After ``mpiexec`` returns,
  the job script exits with 1 if that directory exists.

The job scripts export the environment of ``qsub`` (``-V``), as SLURM does
by default, so submit them from a shell with your POSYDON environment
activated. The scripts change into the submission directory when they start,
and set ``OMP_NUM_THREADS`` to the cores of a task: some PBS systems set it
to all CPUs of a node, even with ``-V``.

To pack tasks, POSYDON needs the size of a node, and the job scripts need the
system's MPI launcher and any site-specific resources. Nothing is assumed:
give them as options. Systems used often can have a preset in ``SITES`` in
``posydon/CLI/schedulers/pbs.py``, selected with ``site=<name>``; options
given explicitly take precedence over the preset.

.. list-table:: PBS options
   :header-rows: 1
   :widths: 25 75

   * - Option
     - Description
   * - ``site``
     - Name of a preset in ``SITES`` whose settings are used for the options
       not given.
   * - ``cores_per_node``, ``memory_per_node``
     - Size of a node: physical cores and memory, e.g. ``128`` and ``256G``.
       Needed when ``tasks_per_node`` is not given; the cores also spread the
       slots over a node. No default: give them, or a ``site``.
   * - ``tasks_per_node``
     - Array tasks per node. The default is the number that fits on a node,
       given the cores and memory per task: the smaller of
       ``cores_per_node`` / cores per task and ``memory_per_node`` / memory
       per task (e.g. ``--mem_per_cpu 4.5G`` gives 56 single-core popsyn
       tasks on a node with 256 GB).
   * - ``max_nodes``
     - Maximum number of nodes of an array job.
   * - ``select``
     - Additional resources of each chunk in ``-l select=N:...``, e.g.
       ``system=<name>`` where a site requires it.
   * - ``chunk_resources``
     - Request the cores (``ncpus``), MPI ranks (``mpiprocs``) and, if the job
       has a memory per core, memory (``mem``) of each chunk in ``-l select``,
       as needed on systems that share nodes between jobs (default:
       ``True``). Sites that allocate whole nodes don't need them.
   * - ``filesystems``
     - Value of ``-l filesystems=``, for sites that require the job to name
       the file systems it uses.
   * - ``launcher``
     - ``pals`` (Cray PALS ``mpiexec``, the default), ``mpich`` (MPICH or
       Intel MPI) or ``openmpi``, or a template with the fields
       ``{mpiexec}``, ``{ntasks}``, ``{ppn}``, ``{depth}`` and ``{nodes}``.
       ``pals`` is
       ``{mpiexec} -n {ntasks} --ppn {ppn} --depth {depth} --cpu-bind depth``;
       ``{mpiexec}`` is the system's ``mpiexec`` (see below), ``{depth}``
       the number of cores per slot: the cores of a node divided evenly
       between the slots, but at least the cores per task. The ``mpich``
       and ``openmpi`` templates have not been tested yet.
   * - ``mpiexec_search``
     - File pattern of the system's ``mpiexec`` (default with ``pals``:
       ``/opt/cray/pals/*/bin/mpiexec``; with other launchers: none). Empty:
       use the ``mpiexec`` in ``PATH``.
   * - ``place``
     - Value of ``-l place=`` (default: ``scatter``).
   * - ``export_env``
     - Export the environment of ``qsub`` (default: ``True``).
   * - ``rerunnable``
     - ``True`` writes ``#PBS -r y``, ``False`` writes ``#PBS -r n``; not set
       by default (a ``site`` preset may set it). A rerunnable job is
       requeued and restarted **from the beginning**, e.g. after being
       preempted; one that isn't may be deleted instead (see
       :ref:`preemption`).
   * - ``task_stats``
     - Directory in which each array task's start, end, CPU time and peak
       memory are recorded (see :ref:`task_stats`). Off by default.
   * - ``task_order``
     - ``dynamic`` (default): with more tasks than slots, a free slot takes
       the next task nobody has taken yet. ``static``: slot *r* runs the tasks
       *r*, *r* + slots, ... assigned when the job starts.
   * - ``queue_dir``
     - Directory of the work queues and the lists of failed tasks
       (default: ``.task_queue`` in the submission directory). It must be on
       a file system shared by all nodes. Each run of a job uses its own
       subdirectory with a counter file and a small claim file per task
       handed out; the directory can be deleted when no job is running.

For example, for nodes with 64 cores and 512 GB and MPICH:

.. code-block:: bash

    --scheduler_option cores_per_node=64 --scheduler_option memory_per_node=512G \
    --scheduler_option launcher=mpich

With ``chunk_resources`` (the default), the jobs request the cores, ranks and
memory they use, e.g. ``#PBS -l select=2:ncpus=64:mpiprocs=64:mem=256gb``, so
they also work where nodes are shared between jobs.

Finding the system's ``mpiexec``
--------------------------------

Installing ``mpi4py`` with conda usually installs conda's own MPI (e.g. Open
MPI) into the environment, whose ``mpiexec`` then comes first in your
``PATH``. It doesn't understand the options of the system's ``mpiexec`` (e.g.
Cray's), and a job using it fails, e.g. with ``An unrecognized option was
included on the mpiexec command line: --ppn``.

The job scripts therefore look for the system's ``mpiexec`` when they start,
with the file pattern ``mpiexec_search`` (with the ``pals`` launcher by
default Cray PALS', ``/opt/cray/pals/*/bin/mpiexec``). If several versions are
installed, the latest one is used, so the scripts keep working after a
system update. If none is found, they use the ``mpiexec`` in ``PATH``.

To use a specific launcher instead, give it in ``launcher``, e.g.

.. code-block:: bash

    --scheduler_option "launcher=/opt/cray/pals/1.8/bin/mpiexec -n {ntasks} --ppn {ppn} --depth {depth} --cpu-bind depth"

(or ``launcher=...`` in the grid ini, ``LAUNCHER = '...'`` in the pipeline's
``[account]`` section).

.. _preemption:

Preemption and reruns
---------------------

A preempted job is killed as a whole: all its nodes and all array tasks
packed into it. Depending on the site, this can happen in queues meant for
preemption, but also in regular queues, e.g. when jobs of a higher-priority
queue need nodes. The scheduler then tries to requeue the job and deletes it
if it isn't rerunnable; ``qstat -xf <job ID>`` shows an exit status of 143
and a comment like ``terminated by Scheduler``. ``qmgr -c "list sched"``
shows the scheduler's preemption settings (``preempt_*``), and
``qmgr -c "list queue <queue>"`` the priority of a queue, where users may
read them.

With ``rerunnable=True``, PBS requeues the job with the same job ID, so
dependent jobs (e.g. the popsyn merge job) stay attached, and restarts the
job script **from the beginning**. Every task of the job is run again:

- MESA grids: set ``skip_finished_runs=True`` in the ``[run_parameters]``
  section of the grid ini. ``posydon-run-grid`` then skips grid points whose
  directory already contains a finished MESA run (one with a termination
  code), instead of deleting and rerunning them. Unfinished runs start from
  the beginning. ``posydon-setup-grid`` warns if the jobs are rerunnable but
  ``skip_finished_runs`` isn't set.
- Population synthesis: all tasks start again, and their new batch files
  replace the old ones. Since the tasks of a job finish at about the same
  time, little is lost compared with a rescue. Alternatively, set
  ``--scheduler_option rerunnable=False``; after a kill,
  ``posydon-popsyn check`` then creates a rescue job for the missing batches
  only. A merge job can always be rerun: it writes the population file from
  scratch and removes the batch files only at the end.

Smaller jobs (fewer nodes) lose less when they are killed.


.. _large_grids:

Large MESA grids
----------------

A MESA grid larger than one job can hold runs as a series of jobs:

1. Set ``max_nodes`` to the job size you want, e.g. ``max_nodes=20`` with
   ``tasks_per_node=64`` gives 1280 slots. Without ``max_nodes``, a job
   would request a slot for every grid point.
2. Set ``skip_finished_runs=True`` in the ``[run_parameters]`` section.
3. Submit the grid job. Its slots work through the grid points in order
   until the walltime ends; runs still going are killed.
4. Submit the same job script again (e.g. ``qsub grid.pbs``). It skips the
   grid points that have finished (within seconds each) and continues with
   the killed and remaining ones. Repeat until all grid points are done.

Runs that need longer than the walltime never finish this way; run them in
a queue with a longer walltime or with more threads per run.

A packed job ends only when its last run ends, and its nodes are charged
until then. A few runs whose timesteps have collapsed can keep a job going
for days after all other runs finished. Set ``max_run_time`` in the
``[run_parameters]`` section (e.g. ``max_run_time='48:00:00'``) to stop such
runs. Stopped runs count as finished for ``skip_finished_runs``, so later jobs
don't run them again.

Two jobs running at the same time on the same grid would not know about
each other's work and could run the same grid point twice, so submit the
next job only after the previous one ended (e.g. with
``qsub -W depend=afterany:<job ID> grid.pbs``).


.. _task_stats:

Per-task statistics
-------------------

The scheduler's own accounting can't show the resources of the individual
tasks of a packed job. With the option ``task_stats=<directory>``, the
task runner records the start, end, exit code, CPU time and peak memory
(including child processes, e.g. MESA) of every task, one CSV file per rank
(PBS) or per array task (SLURM). On SLURM, ``sacct`` shows much of this too;
``task_stats`` gives the same files on both schedulers.
Tasks that were still running when the job was killed have a start but no
end. Summarize them with:

.. code-block:: bash

    python -m posydon.CLI.schedulers.task_stats <directory> --cpus-per-task 4 \
        --cores-per-node 128 --memory-per-node 256G

which prints the numbers of finished, failed and unfinished tasks, the
distribution of run times and peak memory, and a suggested ``tasks_per_node``
for the measured peak memory and the given node size (or ``--site <name>``
for a preset). Add ``--job <job ID>`` to summarize one job when the directory
holds several (e.g. after a rescue).

The peak memory is each task's resident memory, which counts memory shared
between the tasks of a node (e.g. data loaded once per node) in full for
every task, so the suggested ``tasks_per_node`` is cautious in that case.


Examples
--------

Population synthesis, e.g. 1 million binaries per metallicity in 56 tasks
on one node with 128 cores and 256 GB (``--mem_per_cpu 4.5G`` gives 56 tasks
per node):

.. code-block:: bash

    posydon-popsyn setup population_params.ini --n_tasks 56 --mem_per_cpu 4.5G \
        --scheduler pbs --queue <queue> --account <project> \
        --scheduler_option cores_per_node=128 --scheduler_option memory_per_node=256G \
        --walltime 04:00:00 --merge_walltime 02:00:00
    ./pbs_submit.sh

The memory per task depends on the POSYDON version, the data and the ini
file. Measure it first: set the population up with
``--scheduler_option task_stats=stats`` and a small ``number_of_binaries``
(e.g. 20000), run it, and summarize it with ``task_stats`` (see
:ref:`task_stats`). Set ``--mem_per_cpu`` to the peak plus about 1 GB; a node
then holds its memory divided by that many tasks. If the tasks of a node need
more memory than it has, they usually don't fail with an error but slow
down or stall until the walltime.

Run populations from a file system meant for jobs (e.g. a project or scratch
file system) rather than from your home directory. The tasks read the grids
while evolving and load Python when they start, so their run time can vary
severalfold with the load on shared file systems.

MESA grid (``posydon-setup-grid --submission-type pbs --inifile grid.ini``),
in the grid ini file:

.. code-block:: ini

    [pbs]
    ; e.g. 32 runs with 4 threads per node of 128 cores
    number_of_cpus_per_task=4
    job_array=True
    partition={QUEUE}
    account={PROJECT}
    walltime='24:00:00'
    email={YOUR_EMAIL_ADDRESS}
    cores_per_node=128
    memory_per_node=256G
    ; at most 8 nodes (256 slots) per job
    max_nodes=8
    ; rerun the job if it is preempted
    rerunnable=True
    ; optional: record run times and memory per grid point
    task_stats=stats

    [run_parameters]
    ...
    ; keep grid points that already finished (for a series of jobs, or
    ; rerunnable jobs)
    skip_finished_runs=True
    ; stop runs taking longer than this (e.g. with collapsed timesteps)
    max_run_time='12:00:00'

``number_of_nodes`` and ``number_of_mpi_tasks`` are only used without job
arrays (``job_array=False``) and can be left out here: the size of a packed
job is set by ``tasks_per_node`` and ``max_nodes``. If the nodes have
hardware threads (SMT) and MESA uses them well, ``tasks_per_node`` can be set
higher than the cores allow, e.g. ``tasks_per_node=64`` with 4 threads per run
on 128 cores; measure the throughput first.

Post-processing pipeline, in the ``[account]`` section:

.. code-block:: ini

    [account]
        ACCOUNT = '<project>'
        PARTITION = '<queue>'
        WALLTIME = '12:00:00'
        MAILTYPE = 'FAIL'
        EMAIL = 'me@university.edu'
        SCHEDULER = 'pbs'
        CORES_PER_NODE = 128
        MEMORY_PER_NODE = '256G'


Adding a scheduler
==================

Jobs are described by :class:`posydon.CLI.schedulers.base.JobSpec` and
:class:`~posydon.CLI.schedulers.base.ArraySpec`. Commands and log file names
can use the placeholders ``{task_id}``, ``{job_id}`` and ``{job_end}``.

To support another scheduler:

1. Subclass :class:`posydon.CLI.schedulers.base.Scheduler`.
2. Set ``name``, ``extension``, ``submit_program`` and ``options``.
3. Implement ``directives``, ``body``, ``submit_line`` and ``mpi_launcher``.
4. Add the class to ``SCHEDULERS`` in ``posydon/CLI/schedulers/__init__.py``.

All tools then accept the new scheduler name.
