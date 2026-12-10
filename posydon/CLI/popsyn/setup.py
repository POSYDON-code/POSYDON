"""Utility functions for POSYDON population synthesis command line interface."""

__authors__ = [
    "Max Briel <max.briel@gmail.com>",
]

import ast
import os

from posydon.CLI.io import (
    create_bash_submit_script,
    create_job_scripts,
    create_python_scripts,
    submit_script_name,
    write_run_settings,
)
from posydon.CLI.schedulers import (
    SCHEDULERS,
    get_scheduler,
    normalize_scheduler_name,
    scheduler_names,
    scheduler_options_from_mapping,
)
from posydon.grids.SN_MODELS import get_SN_MODEL_NAME
from posydon.popsyn.io import (
    binarypop_kwargs_from_parser,
    parse_inifile,
    resolved_inifile_name,
    simprop_kwargs_from_parser,
    write_resolved_inifile,
)
from posydon.utils.common_functions import convert_metallicity_to_string
from posydon.utils.ini_defaults import default_section_names, section_defaults
from posydon.utils.posydonwarning import Pwarn


def check_SN_MODEL_validity(simprop_kwargs, verbose_on_fail=True):
    '''Checks if the step_SN model is valid for this script

    Parameters
    ----------
    simprop_kwargs : dict
        the SimulationProperties kwargs of the ini file, see
        `posydon.popsyn.io.simprop_kwargs_from_parser`
    verbose_on_fail : bool (default: True)
        if `True` rerun the model selection with verbose mode if this failed

    Returns
    -------
    bool
        True if the model is valid, use_interp_values=False, or [step_SN]
        uses a class that is not a StepSN; False otherwise
    '''
    # imported here, since the step classes are only needed for this check
    from posydon.binary_evol.SN.step_SN import StepSN

    SN_class, SN_kwargs = simprop_kwargs['step_SN']
    # the SN model check only applies to POSYDON's SN step; a custom class
    # does not use the SN models of the grids
    if not (isinstance(SN_class, type) and issubclass(SN_class, StepSN)):
        return True
    # check the values the step runs with: a section, which swaps in a
    # subclass of StepSN, only lists some keys and the class fills in the rest
    step_SN_MODEL = {**SN_class.DEFAULT_KWARGS, **SN_kwargs}
    # always allow the use of non-interpolation values
    if step_SN_MODEL['use_interp_values'] == False:
        return True
    # step_SN MODEL check
    SN_MODEL_NAME_SEL = get_SN_MODEL_NAME(step_SN_MODEL)

    if SN_MODEL_NAME_SEL is None:
        if verbose_on_fail:
            get_SN_MODEL_NAME(step_SN_MODEL, verbose=True)
        return False
    else:
        return True

def check_flow_steps(simprop_kwargs, sections):
    '''Checks that the flow and the configured steps match

    Every step the flow chart can send a binary to must have a section in the
    ini file (or in the default ini file it is stacked on). Step sections that
    are neither used by the flow nor part of the default ini file raise a
    warning, since they usually point to a typo in a section name.

    Parameters
    ----------
    simprop_kwargs : dict
        the SimulationProperties kwargs of the ini file, see
        `posydon.popsyn.io.simprop_kwargs_from_parser`
    sections : iterable of str
        the names of all sections of the ini file

    Raises
    ------
    ValueError
        if the ini file has no [flow] section, or if the flow references
        steps that are not configured in the ini file
    '''
    if 'flow' not in simprop_kwargs:
        raise ValueError("The ini file has no [flow] section.")

    flow_function, flow_kwargs = simprop_kwargs['flow']
    flow_steps = set(flow_function(**flow_kwargs).values())
    configured_steps = {key for key in simprop_kwargs
                        if key.startswith('step_')}

    default_steps = default_section_names()

    missing_steps = sorted(flow_steps - configured_steps)
    if missing_steps:
        raise ValueError("The flow uses steps that are not configured in the "
                         f"ini file: {missing_steps}. Add a section for each "
                         "of them.")

    # simprop_kwargs only holds sections with an import key; a misspelled
    # section that only sets parameters is found in the ini file itself
    step_sections = {section for section in sections
                     if section.startswith('step_')}
    unused_steps = sorted((configured_steps | step_sections)
                          - flow_steps - default_steps)
    if unused_steps:
        Pwarn(f"The ini file configures steps that the flow never uses: "
              f"{unused_steps}. Check the section names for typos.",
              "StepWarning")

def validate_ini_file(ini_file):
    '''Validates the ini file for population synthesis

    Parameters
    ----------
    ini_file : str or list of str
        the path to the ini file, or the paths to several ini files, which
        are stacked in the given order (later files overwrite earlier ones)

    Returns
    -------
    ConfigParser
        the ini file(s) stacked on the default ini file, see
        `posydon.popsyn.io.parse_inifile`; the setup reuses it, so the ini
        file is parsed and the steps are imported only once

    Raises
    ------
    FileNotFoundError
        if an ini file does not exist
    ValueError
        if the step_SN MODEL is not valid for this script, or if the flow
        and the configured steps do not match
    '''
    ini_files = [ini_file] if isinstance(ini_file, str) else list(ini_file)
    for path in ini_files:
        if not os.path.exists(path):
            raise FileNotFoundError(f'File {path} not found')

    parser = parse_inifile(ini_file)
    simprop_kwargs = simprop_kwargs_from_parser(parser)

    check_flow_steps(simprop_kwargs, parser.sections())

    if not check_SN_MODEL_validity(simprop_kwargs):
        raise ValueError("The step_SN MODEL is not valid for this script. "
                         "Please check the MODEL in the ini file")

    return parser

SCHEDULER_SECTION = 'scheduler'

def scheduler_from_parser(parser):
    '''Read the job scheduler and job settings from the [scheduler] section

    The default ini file provides the scheduler (`scheduler`) and the job
    settings of the run (`n_tasks`, `walltime`, ...), so a user ini file, or
    a separate scheduler ini file stacked on it, only gives the values that
    differ from the defaults. All other keys of the section are options of
    the selected scheduler (e.g. `exclude` for SLURM).

    Parameters
    ----------
    parser : ConfigParser
        the ini file(s) stacked on the default ini file, see
        `posydon.popsyn.io.parse_inifile`

    Returns
    -------
    scheduler : Scheduler
        the job scheduler backend with its options
    jobs : dict
        the job settings of the run, see `posydon.CLI.io.create_job_scripts`

    Raises
    ------
    ValueError
        if the scheduler is not available, if a key is neither a job setting
        nor an option of the scheduler (usually a typo), or if n_tasks is not
        a positive integer
    '''
    values = section_defaults(SCHEDULER_SECTION)
    if parser.has_section(SCHEDULER_SECTION):
        values.update({key: ast.literal_eval(value)
                       for key, value in parser[SCHEDULER_SECTION].items()})

    name = normalize_scheduler_name(values.pop('scheduler'), default=None)
    if name is None:
        raise ValueError(f"The scheduler in the [{SCHEDULER_SECTION}] section "
                         "is not available; use one of "
                         f"{list(scheduler_names())}.")

    job_keys = set(section_defaults(SCHEDULER_SECTION)) - {'scheduler'}
    jobs = {key: value for key, value in values.items() if key in job_keys}
    other = {key: value for key, value in values.items()
             if key not in job_keys}

    options = scheduler_options_from_mapping(name, other)
    unknown = sorted(key for key in other if key.lower() not in options)
    if unknown:
        raise ValueError(f"Unknown keys in the [{SCHEDULER_SECTION}] section: "
                         f"{unknown}. They are neither job settings "
                         f"({sorted(job_keys)}) nor options of the {name} "
                         f"scheduler ({sorted(SCHEDULERS[name].options)}). "
                         "Check them for typos.")

    n_tasks = jobs['n_tasks']
    if (not isinstance(n_tasks, int) or isinstance(n_tasks, bool)
            or n_tasks < 1):
        raise ValueError(f"n_tasks in the [{SCHEDULER_SECTION}] section must "
                         f"be a positive integer, not {n_tasks!r}.")

    return get_scheduler(name, **options), jobs

################################################
### Main function to setup population synthesis
################################################

def setup_popsyn_function(args):
    '''Function to setup the population synthesis run

    Parameters
    ----------
    args : argparse.Namespace
        the arguments passed to the function; `args.ini_files` is the list
        of ini files; the job scheduler and the job settings come from their
        [scheduler] section
    '''

    # the ini files are stacked in the given order on the default ini file
    ini_files = args.ini_files
    if isinstance(ini_files, str):
        ini_files = [ini_files]

    # validate the ini file(s); the parsed content is reused below
    parser = validate_ini_file(ini_files)
    # job scheduler (e.g. SLURM) writing the job scripts, and job settings
    scheduler, jobs = scheduler_from_parser(parser)

    # write all parameters of the run (defaults + user ini files) to one
    # file, named after the first user ini file; the jobs read this file, so
    # later changes of the defaults or of the user ini files do not change
    # the run
    resolved_ini = os.path.abspath(resolved_inifile_name(ini_files[0]))
    write_resolved_inifile(ini_files, resolved_ini, parser=parser)
    print(f"Wrote the resolved ini file with all parameters: {resolved_ini}")

    synpop_params = binarypop_kwargs_from_parser(parser)
    # warn if mass ratio q = M2/M1 could fall below 0.05
    if synpop_params['secondary_mass_scheme'] == 'flat_mass_ratio':
        q_min_possible = (synpop_params['secondary_mass_min']
                          / synpop_params['primary_mass_max'])
        if q_min_possible < 0.05:
            Pwarn(
                f"With secondary_mass_min="
                f"{synpop_params['secondary_mass_min']} and "
                f"primary_mass_max="
                f"{synpop_params['primary_mass_max']}, the mass "
                f"ratio q=M2/M1 can be as low as {q_min_possible:.4f}. "
                f"Some binaries with q<0.05 might fall outside the POSYDON "
                f"default grids.",
                "InappropriateValueWarning"
            )

    metallicities = synpop_params['metallicities']
    if synpop_params['number_of_binaries'] / jobs['n_tasks'] < 1:
        raise ValueError("The number of binaries is less than the number of"
                         " tasks (n_tasks). Please increase the number of"
                         " binaries or decrease n_tasks in the [scheduler]"
                         " section")

    # create the run_metallicity and merge_metallicity scripts
    create_python_scripts(resolved_ini)

    for met in metallicities:
        # create log directory
        str_met = convert_metallicity_to_string(met)
        os.makedirs(f'{str_met}_logs', exist_ok=True)

        # create the job array and merge scripts for this metallicity
        create_job_scripts(met, jobs, scheduler)

    # save the job settings for `posydon-popsyn check`
    write_run_settings(jobs, scheduler)

    # create bash submission script for all metallicities at once
    create_bash_submit_script(submit_script_name(scheduler), metallicities,
                              scheduler=scheduler)
