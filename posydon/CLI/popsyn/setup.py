"""Utility functions for POSYDON population synthesis command line interface."""

__authors__ = [
    "Max Briel <max.briel@gmail.com>",
]

import os

from posydon.CLI.io import (
    create_bash_submit_script,
    create_python_scripts,
    create_slurm_scripts,
)
from posydon.grids.SN_MODELS import (
    MALTSEV_MECHANISMS,
    get_SN_MODEL_NAME,
    missing_SN_MODEL_parameters,
)
from posydon.popsyn.io import (
    binarypop_kwargs_from_parser,
    parse_inifile,
    resolved_inifile_name,
    simprop_kwargs_from_parser,
    write_resolved_inifile,
)
from posydon.utils.common_functions import convert_metallicity_to_string
from posydon.utils.ini_defaults import default_section_names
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

    Raises
    ------
    ValueError
        If a Maltsev+25 mechanism is combined with use_interp_values=True.
        Their outcome is partly stochastic (NS or fallback BH), so it has to
        be computed during the population synthesis with its own random
        numbers instead of being taken from a single realisation stored in
        the grids and interpolators.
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
    mechanism = step_SN_MODEL.get('mechanism')
    use_interp_values = step_SN_MODEL.get('use_interp_values')

    # stochastic prescriptions cannot use the values stored in the grids
    if (mechanism in MALTSEV_MECHANISMS) and use_interp_values:
        raise ValueError(
            f"The mechanism '{mechanism}' cannot be used with "
            "use_interp_values = True: its NS/fallback-BH outcome is drawn "
            "randomly and has to be computed during the population synthesis. "
            "Set use_interp_values = False in the [step_SN] section of the "
            "ini file.")

    # Report mechanism-specific parameters missing from the ini separately;
    # the matching below would only say that nothing matched.
    missing = missing_SN_MODEL_parameters(step_SN_MODEL)
    if len(missing) > 0:
        Pwarn(f"The mechanism '{mechanism}' requires {missing} to be set in "
              "the [step_SN] section of the ini file.",
              "IncompletenessWarning")
        return False

    # always allow the use of non-interpolation values
    if use_interp_values == False:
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
    ini_file : str
        the path to the ini file

    Returns
    -------
    ConfigParser
        the ini file stacked on the default ini file, see
        `posydon.popsyn.io.parse_inifile`; the setup reuses it, so the ini
        file is parsed and the steps are imported only once

    Raises
    ------
    FileNotFoundError
        if the ini file does not exist
    ValueError
        if the step_SN MODEL is not valid for this script, or if the flow
        and the configured steps do not match
    '''
    if not os.path.exists(ini_file):
        raise FileNotFoundError(f'File {ini_file} not found')

    parser = parse_inifile(ini_file)
    simprop_kwargs = simprop_kwargs_from_parser(parser)

    check_flow_steps(simprop_kwargs, parser.sections())

    if not check_SN_MODEL_validity(simprop_kwargs):
        raise ValueError("The step_SN MODEL is not valid for this script. "
                         "Please check the MODEL in the ini file")

    return parser

################################################
### Main function to setup population synthesis
################################################

def setup_popsyn_function(args):
    '''Function to setup the population synthesis run

    Parameters
    ----------
    args : argparse.Namespace
        the arguments passed to the function
    '''

    # validate the ini file; its parsed content is reused below
    parser = validate_ini_file(args.ini_file)

    # write all parameters of the run (defaults + user ini file) to one file;
    # the jobs read this file, so later changes of the defaults or of the
    # user ini file do not change the run
    resolved_ini = os.path.abspath(resolved_inifile_name(args.ini_file))
    write_resolved_inifile(args.ini_file, resolved_ini, parser=parser)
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
    if synpop_params['number_of_binaries'] / args.job_array < 1:
        raise ValueError("The number of binaries is less than the job array"
                         " length. Please increase the number of binaries or"
                         " decrease the job array length")

    # create the run_metallicity and merge_metallicity scripts
    create_python_scripts(resolved_ini)

    for met in metallicities:
        # create log directory
        str_met = convert_metallicity_to_string(met)
        os.makedirs(f'{str_met}_logs', exist_ok=True)

        # create SLURM array submission script for this metallicity
        create_slurm_scripts(met, args)

    # create bash submission script for all metallicities at once
    create_bash_submit_script('slurm_submit.sh', metallicities)
