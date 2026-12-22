import numpy as np
import emcee
import matplotlib
from matplotlib import pyplot as plt
import snec_model_interpolator as interp
import pandas as pd
import os
import csv
from scipy.stats import chi2
from scipy.integrate import trapezoid
import models as mod
import datetime
import json
import hashlib
import subprocess
from pathlib import Path
matplotlib.use('Agg')

plt.rc('font', size=20)          # controls default text sizes
plt.rc('axes', titlesize=20)     # fontsize of the axes title
plt.rc('axes', labelsize=20)    # fontsize of the x and y labels
plt.rc('xtick', labelsize=16)    # fontsize of the tick labels
plt.rc('ytick', labelsize=16)    # fontsize of the tick labels
plt.rc('legend', fontsize=14)    # legend fontsize
plt.rc('figure', titlesize=30)  # fontsize of the figure title
plt.rcParams['font.sans-serif'] = 'Arial'
plt.rcParams['xtick.major.pad']='0.2' #sondos added this to make spacing between the ticklables and axes in the corner plots
plt.rcParams['ytick.major.pad']='0.2' #sondos added this to make spacing between the ticklables and axes in the corner plots

colors = {'u': 'purple', 'g': 'teal', 'r': 'red', 'i': 'maroon', 'z': 'black', 'U': 'purple',
          'B': 'blue', 'V': 'green', 'R': 'red', 'I': 'maroon'}

# multiplicative factor for SNEC's predicted photospheric velocities to Fe II velocities,
# found to be equal about 1.4, by fitting to all the SNe in our sample
T_thresh = 10 ** 3.5
models = {}

def polyfit_to_distribution(array_walker_results, res_dir):
    name = array_walker_results.name
    counts, bin_edges = np.histogram(array_walker_results, bins=20)
    fig, ax = plt.subplots()
    ax.hist(array_walker_results, density=True, bins=20)
    bin_widths = np.diff(bin_edges)
    x = bin_edges[:-1] + (bin_widths / 2)
    y = counts
    area = trapezoid(y, dx=bin_widths[0])
    y = y / area
    polymod = np.polynomial.Polynomial.fit(x, y, deg=12)
    ax.plot(x, y, color='black')
    dense_x = np.arange(np.min(x), np.max(x), (np.max(x)-np.min(x))/50)
    ax.plot(dense_x, [polymod(i) for i in dense_x], color='orange')
    fig.savefig(os.path.join(res_dir, str(name) + '_first_step_dist.pdf'))
    return polymod


def load_surrounding_models(requested, ranges_dict, fitting_type, LumThreshold=False):
    mod.load_surrounding_models_local(models, requested, ranges_dict, fitting_type, LumThreshold)


def theta_in_range(theta, ranges_dict):
    Mzams = theta[0]
    E = theta[2]
    if Mzams > 11 and E < 0.5:
        return False
    else:
        ranges_list = dict_to_list(ranges_dict)
        truth_value = True
        for i in range(len(ranges_list)):
            truth_value = truth_value and\
                          (ranges_list[i][0] <= theta[i] <= ranges_list[i][-1])
        return truth_value

def log_prior(theta, ranges_dict, nonuniform_priors=None):
    """
    Parameters
    ----------
    theta: vector containing a specific set of parameters theta = [Mzams, Ni, E, R, K, Mix, S, t].
    where:
    R = ΔR_CSM = R_ext - R_star
    (CSM thickness in solar radii)

    ranges_dict : as provided by the user, in the form of (example):
    ranges_dict =  {Mzams : [13.0, 14.0, 15.0, 16.0],
                    Ni : [0.02, 0.07, 0.12, 0.17],
                    E : [0.7, 0.9, 1.1, 1.3, 1.5],
                    Mix : [5.0, 8.0],
                    R : [0.1, 0.1],
                    K : [0.1, 0.1],
                    S : [0.8, 1.2],
                    t : no days to model[-15, +15]}
    """
    if not theta_in_range(theta, ranges_dict):
        return -np.inf
    else:
        if nonuniform_priors is None:
            # flat probability for all means p=1 for all, and log_p=0, so sum is also 0.
            return 0.0
        else:
            param_dict = {'Mzams': theta[0], 'Ni': theta[1], 'E': theta[2], 'R': theta[3],
                          'K': theta[4], 'Mix': theta[5], 'S': theta[6], 't': theta[7]}
            log_prior = 0.0
            for param in list(nonuniform_priors.keys()):
                if 'gaussian' in nonuniform_priors[param]:
                    mu = nonuniform_priors[param]['gaussian']['mu']
                    sigma = nonuniform_priors[param]['gaussian']['sigma']
                    log_prior += np.log(1.0 / (np.sqrt(2 * np.pi) * sigma)) - 0.5 * (param_dict[param] - mu) ** 2 / sigma ** 2

                if 'polynomial' in nonuniform_priors[param]:
                    probability = nonuniform_priors[param]['polynomial'](param_dict[param])
                    if not np.isfinite(probability) or probability <= 0:
                        return -np.inf
                    log_prior += np.log(probability)

            return log_prior


def dict_to_list(dict):
    l = []
    for key in dict.keys():
        l.append(dict[key])
    return l


def chi_square_norm(x, y, dy, x_fit, y_fit):
    y_fit_on_data_x = np.interp(x, x_fit, y_fit)
    return np.sum(((y - y_fit_on_data_x) / dy) ** 2)


def interp_yfit(theta, ranges_dict, fitting_type, data_x, filter=False):
    surrounding_values = mod.get_surrouding_values(theta[0:6], ranges_dict)
    load_surrounding_models(theta[0:6], ranges_dict, fitting_type)
    y_fit = interp.snec_interpolator(theta[0:6], surrounding_values, models[fitting_type], data_x, filter)
    return y_fit


def temp_thresh_cutoff(requested_theta, ranges_dict, data_x):
    temp_fit = interp_yfit(requested_theta, ranges_dict, 'temp', data_x)
    max_x = 0
    if not isinstance(temp_fit, str):
        valid = temp_fit >= T_thresh

        if np.any(valid):
            max_x = np.max(data_x[valid])
    return max_x, temp_fit


def calc_likelihood(data_x,data_y,data_dy,y_fit,normalization):
    if len(data_y)<2:
        return -np.inf
    df=len(data_y)-1
    if normalization:
        norm=len(data_y)
    else:
        norm=1
    return chi2.logpdf(chi_square_norm(data_x,data_y,data_dy,data_x,y_fit),df)/norm


def calc_lum_likelihood(theta, data_dict, ranges_dict, normalization, LumThreshold=False):
    data = data_dict['lum']
    data_x = data['t_from_explosion']
    data_x_moved = data_x - theta[7]
    if LumThreshold:
        max_x, temp_fit = temp_thresh_cutoff(theta[0:6], ranges_dict, data_x_moved)
        data = data.loc[data_x_moved <= max_x]
        data_x_moved = data_x_moved[data_x_moved <= max_x]
    data_y = data['Lum']
    data_dy = data['dLum0']
    y_fit = interp_yfit(theta, ranges_dict, 'lum', data_x_moved)
    if not isinstance(y_fit, str):
        # multiply whole graph by scaling factor
        y_fit = y_fit * theta[6]
        likeli = calc_likelihood(data_x_moved, data_y, data_dy, y_fit, normalization)
        return likeli
    else:
        # print('impossible SN')
        return - np.inf


def calc_veloc_likelihood(theta, data_dict, ranges_dict, normalization):
    data = data_dict['veloc']
    data_x = data['t_from_explosion']
    data_x_moved = data_x - theta[7]
    # apply temperature threshold on time
    max_x, temp_fit = temp_thresh_cutoff(theta[0:6], ranges_dict, data_x_moved)
    data = data.loc[data_x_moved <= max_x]
    data_x_moved = data_x_moved[data_x_moved <= max_x]
    # veloc data
    data_y = data['veloc']
    data_dy = data['dveloc']
    y_fit = interp_yfit(theta, ranges_dict, 'veloc', data_x_moved)
    if not isinstance(y_fit, str):
        # calculate the log likelihood
        likeli = calc_likelihood(data_x_moved, data_y, data_dy, y_fit, normalization)
        return likeli
    else:
        # print('impossible SN')
        return - np.inf


def calc_mag_likelihood(theta, data_dict, ranges_dict, normalization):
    data = data_dict['mag']
    likeli = 0
    any_filter_data = False
    y_fit = {}
    filters = list(data['filter'].unique())
    data_x = data['t_from_explosion']
    data_x_moved = data_x - theta[7]
    # apply temperature threshold on time
    max_x, temp_fit = temp_thresh_cutoff(theta[0:6], ranges_dict, data_x_moved)
    data = data.loc[data_x_moved <= max_x]
    # mag data
    for filt in filters:
        data_filt = data.loc[data['filter'] == filt]
        data_x_filt_moved = data_filt['t_from_explosion'] - theta[7]
        data_y_filt = data_filt['abs_mag']
        data_dy_filt = data_filt['dmag']
        y_fit[filt] = interp_yfit(theta, ranges_dict, 'mag', data_x_filt_moved, filter=filt)
        if not isinstance(y_fit[filt], str):
            # multiply whole graph by scaling factor
            y_fit[filt] = y_fit[filt] -2.5*np.log10(theta[6])
            # calculate the log likelihood
            likeli += calc_likelihood(data_x_filt_moved, data_y_filt, data_dy_filt, y_fit[filt],
                                      normalization)
            any_filter_data = True
    if any_filter_data:
        return likeli
    else:
        return - np.inf


def log_likelihood(theta, data, ranges_dict, fitting_type, LumThreshold, normalization):
    """
    Parameters
    ----------
    theta: vector containing a specific set of parameters theta = [Mzams, Ni, E, R, K, Mix, S, t].

    ranges_dict : as provided by the user, in the form described above

    fitting_type : lum, mag, veloc
    """
    # print(theta)
    # ranges_list = dict_to_list(ranges_dict)
    # print(ranges_list)
    if theta_in_range(theta, ranges_dict):

        # Reject explosion times later than any observed detection.
        for dtype in ['lum', 'mag', 'veloc']:
            if dtype in fitting_type:
                data_x_moved = data[dtype]['t_from_explosion'] - theta[7]
                if np.any(data_x_moved < 0):
                    return -np.inf

        # print('ok SN')
        load_surrounding_models(theta[0:6], ranges_dict, fitting_type, LumThreshold)
        args = [theta, data, ranges_dict, normalization]
        log_likeli = 0
        if_flag = 0
        if 'lum' in fitting_type:
            #args.append(LumThreshold)       #is this neccesarily? the code doesnt run with this line:
            #                                 TypeError:calc_veloc_likelihood() takes 4 positional arguments but 5 were given
            log_likeli += calc_lum_likelihood(*args, LumThreshold=LumThreshold)
            if_flag = 1
        if 'mag' in fitting_type:
            log_likeli += calc_mag_likelihood(*args)
            if_flag = 2
        if 'veloc' in fitting_type:
            log_likeli += calc_veloc_likelihood(*args)
            if_flag = 3
        if if_flag == 0:
            print('fitting_type should be: lum, mag, veloc, or a combination of those separated by a dash')
    else:
        # print('log lik')
        # print(theta)
        # print(ranges_dict)
        # print('out of range')
        return - np.inf  # just a very big number so it won't go past the edge values
    # print('loglik', log_likeli)
    return log_likeli



def log_posterior(theta, data, ranges_dict, fitting_type, csm, LumThreshold, normalization, nonuniform_priors):
    if not csm:
        theta =list(np.insert(theta, 3, np.zeros((2,)), axis=0))
    if theta_in_range(theta, ranges_dict):
        lp = log_prior(theta, ranges_dict, nonuniform_priors)
        ll = log_likelihood(theta, data, ranges_dict, fitting_type, LumThreshold, normalization)
        log_post = lp + ll
        # print('logpost', log_post)
        return log_post
    else:
        # print('log pos')
        # print(theta)
        # print(ranges_dict)
        # print('out of range')
        return - np.inf  # just a very big number so it won't go past the edge values


def initial_guesses(ranges_dict, n_walkers, csm):
    guesses = []
    params = list(ranges_dict.keys())
    if not csm:
        params = [param for param in params if param not in ['R', 'K']]
    while len(guesses) < n_walkers:
        guess = np.array([np.random.rand() *
                          (ranges_dict[param][-1] - ranges_dict[param][0]) + ranges_dict[param][0]
                          for param in params])
        theta = guess if csm else np.insert(guess, 3, [0., 0.])
        if theta_in_range(theta, ranges_dict):
            guesses.append(guess)
    return np.array(guesses)


def load_SN_data(run_type, SN_name):
    SN_data_all = {}
    if 'lum' in run_type:
        # import SN bolometric lum SNEC_models
        data_lum = import_lum(SN_name)
        SN_data_all['lum'] = data_lum
    if 'mag' in run_type:
        # import SN mag SNEC_models
        data_mag = import_mag(SN_name)
        SN_data_all['mag'] = data_mag
    if 'veloc' in run_type:
        # import SN photospheric velocities SNEC_models
        data_veloc = import_veloc(SN_name)
        SN_data_all['veloc'] = data_veloc
    return SN_data_all


def S_prior(SN_name):
    # calculate range for the scaling parameter, which is derived from the uncertainty in distance
    # (in Mpc, provided in the table distances.csv')
    distances = pd.read_csv(os.path.join('SN_data', 'distances.csv'))
    distance = float(distances.loc[distances['SN_name'] == SN_name]['distance'].item())
    distance_err = float(distances.loc[distances['SN_name'] == SN_name]['distance_err'].item())
    sigma_S = 2 * distance_err / distance
    S_range = [max(1e-6,1.-3*sigma_S),1.+3*sigma_S]
    return S_range, sigma_S


def save_param_results(sampler_chain, ranges_dict, burn_in, res_dir):
    if not 0 <= burn_in < sampler_chain.shape[1]:
        raise ValueError("Invalid burn-in value.")
    params = list(ranges_dict.keys())
    results = {}
    for i, param in enumerate(params):
        posterior_samples = sampler_chain[:, burn_in:, i]
        avg = np.mean(posterior_samples)
        p16, p84 = np.percentile(posterior_samples, [16, 84])
        results[param] = avg
        results[param + '_lower'] = avg - p16
        results[param + '_upper'] = p84 - avg
    with open(os.path.join(res_dir, 'final_results.csv'), 'w') as f:
        w = csv.DictWriter(f, results.keys())
        w.writeheader()
        w.writerow(results)
    return results


def file_sha256(filepath):
    sha256 = hashlib.sha256()
    with open(filepath, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            sha256.update(chunk)
    return sha256.hexdigest()

def get_input_metadata(SN_name, fitting_type):
    input_files = [os.path.join('SN_data', 'distances.csv')]
    for data_type in ['lum', 'mag', 'veloc']:
        if fitting_type is not None and data_type in fitting_type:
            input_files.append(os.path.join('SN_data', SN_name + '_' + data_type))
    input_hashes = {}
    for filepath in input_files:
        if os.path.isfile(filepath):
            input_hashes[filepath] = file_sha256(filepath)
        else:
            input_hashes[filepath] = 'missing'
    return json.dumps(input_hashes)

def get_code_metadata():
    code_dir = Path(__file__).resolve().parent
    git_commit = 'unknown'
    git_dirty = 'unknown'
    try:
        git_commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'],
                                             cwd=str(code_dir), stderr=subprocess.DEVNULL).decode().strip()
        git_status = subprocess.check_output(['git', '-c', 'core.precomposeunicode=false', 'status', '--porcelain'],
                                             cwd=str(code_dir), stderr=subprocess.DEVNULL).decode().strip()
        git_dirty = bool(git_status)
    except (OSError, subprocess.CalledProcessError):
        pass
    code_files = ['mcmc_snec.py', 'run_mcmc_snec_for_all_SNe.py', 'models.py', 'snec_model_interpolator.py']
    code_hashes = {}
    for filename in code_files:
        filepath = code_dir / filename
        if filepath.is_file():
            code_hashes[filename] = file_sha256(filepath)
        else:
            code_hashes[filename] = 'missing'
    return {'git_commit': git_commit, 'git_dirty': git_dirty, 'code_sha256': json.dumps(code_hashes)}


def serialize_priors(nonuniform_priors):
    priors = {}
    for param, prior in (nonuniform_priors or {}).items():
        priors[param] = {}
        if 'gaussian' in prior:
            priors[param]['gaussian'] = {
                'mu': float(prior['gaussian']['mu']),
                'sigma': float(prior['gaussian']['sigma'])
            }
        if 'polynomial' in prior:
            polynomial = prior['polynomial']
            priors[param]['polynomial'] = {
                'coef': polynomial.coef.tolist(),
                'domain': polynomial.domain.tolist(),
                'window': polynomial.window.tolist()
            }
    return json.dumps(priors)


def write_params_file(parameter_ranges, SN_name, n_walkers, n_steps,
                      csm, LumThreshold, normalization, burn_in,
                      time_now, output_dir, fitting_type=None,
                      fitting_mode=None, fitting_stage=1,
                      nonuniform_priors=None):

    # Record the Gaussian prior actually used for S.
    S_gaussian = (nonuniform_priors or {}).get('S', {}).get('gaussian')

    gaussian_prior_S = S_gaussian is not None
    S_prior_mu = S_gaussian['mu'] if gaussian_prior_S else None
    S_prior_sigma = S_gaussian['sigma'] if gaussian_prior_S else None
    code_metadata = get_code_metadata()
    run_param_df = pd.DataFrame.from_dict({'SN_name': SN_name,
                                           'Mzams_range': str(parameter_ranges['Mzams']),
                                           'Ni_range': str(parameter_ranges['Ni']),
                                           'E_final_range': str(parameter_ranges['E']),
                                           'R_range': str(parameter_ranges['R']),
                                           'K_range': str(parameter_ranges['K']),
                                           'Mix_range': str(parameter_ranges['Mix']),
                                           'Scaling_range': str(parameter_ranges['S']),
                                           't_range': str(parameter_ranges['t']),
                                           'n_walkers': n_walkers, 'n_steps': n_steps,
                                           'burn_in': burn_in,
                                           'chain_order': 'walker-major',
                                           'csm': csm,
                                           'normalization': normalization,
                                           'Tthreshold_lum' : LumThreshold,
                                           'time': time_now,
                                           'fitting_type': fitting_type,
                                           'fitting_mode': fitting_mode,
                                           'fitting_stage': fitting_stage,
                                           'gaussian_prior_S': gaussian_prior_S,
                                           'S_prior_mu': S_prior_mu,
                                           'S_prior_sigma': S_prior_sigma,
                                           'nonuniform_priors': serialize_priors(nonuniform_priors),
                                           'git_commit': code_metadata['git_commit'],
                                           'git_dirty': code_metadata['git_dirty'],
                                           'code_sha256': code_metadata['code_sha256'],
                                           'input_sha256': get_input_metadata(SN_name, fitting_type)}, orient='index')
    # Preserve first-stage metadata for two-step fitting.
    if fitting_mode in ('twostep', 'twostep-carryover') and fitting_stage == 1:
        filename = 'run_parameters_stage1.csv'
    else:
        filename = 'run_parameters.csv'

    run_param_df.to_csv(os.path.join(output_dir, filename))



def save_3d_array(list_3d, output_dir, type, step):
    array = np.array(list_3d)
    m_shape = array.shape
    array = array.reshape(m_shape[0], m_shape[1] * m_shape[2])
    np.savetext(os.path.join(output_dir, type+ '_models_step' + str(step) + '.txt'), array)


def import_lum(SN_name):
    lum_path = os.path.join('SN_data', SN_name + '_lum')
    data_lum = pd.read_csv(lum_path)
    return data_lum


def import_veloc(SN_name):
    veloc_path = os.path.join('SN_data', SN_name + '_veloc')
    data_veloc = pd.read_csv(veloc_path)
    data_veloc.rename({'absorption_mean_velocity': 'veloc', 'absorption_std_velocity': 'dveloc'}, axis='columns', inplace=True)
    data_veloc = data_veloc.loc[data_veloc['line'] == 'FeII 5169'].copy()
    # Require user-supplied velocity uncertainties.
    if 'dveloc' not in data_veloc.columns:
        raise ValueError(f"{SN_name}: Missing velocity uncertainties. Please provide the 'absorption_std_velocity' or 'dveloc' column.")
    # Ensure that all velocity uncertainties are finite and positive.
    data_veloc['dveloc'] = pd.to_numeric(data_veloc['dveloc'], errors='coerce')
    invalid = ~np.isfinite(data_veloc['dveloc']) | (data_veloc['dveloc'] <= 0)
    if invalid.any():
        raise ValueError(f"{SN_name}: Found {invalid.sum()} invalid Fe II 5169 velocity uncertainties. All uncertainties must be finite and positive.")

    data_veloc.sort_values(by=['t_from_explosion'], inplace=True)
    return data_veloc


def import_mag(SN_name):
    mag_path = os.path.join('SN_data', SN_name + '_mag')
    data_filepath = os.path.join(mag_path)
    data_mag = pd.read_csv(data_filepath, usecols=['dmag', 'filter', 'abs_mag', 't_from_explosion'])
    filters = list(data_mag['filter'].unique())
    # filters = list(set(filters).intersection(['u', 'g', 'r', 'i', 'z', 'U', 'B', 'V', 'R', 'I']))
    filters = list(set(filters).intersection(['g', 'r', 'i', 'z', 'B', 'V', 'R', 'I']))
    data_mag = data_mag.loc[data_mag['filter'].isin(filters)]
    data_mag = data_mag.sort_values('t_from_explosion')
    return data_mag


def emcee_fit_params(SN_name, res_dir, n_walkers, n_steps, burn_in,
                     ranges_dict, fitting_type, csm, LumThreshold=False,
                     normalization=False, nonuniform_priors=None,
                     init_guesses=None, fitting_mode=None,
                     fitting_stage=1):
    if csm:
        n_params = 8
    else:
        n_params = 6

    data = load_SN_data(fitting_type, SN_name)

    if init_guesses is None:
        # Restrict the initial explosion-time shifts to physically valid values.
        earliest_detection = min(
            observations['t_from_explosion'].min()
            for observations in data.values()
            if not observations.empty
        )

        initial_ranges = ranges_dict.copy()

        t_min = ranges_dict['t'][0]
        t_max = min(ranges_dict['t'][-1], earliest_detection)

        if t_max <= t_min:
            raise ValueError("No physically valid explosion-time range.")

        initial_ranges['t'] = [t_min, t_max]

        init_guesses = initial_guesses(initial_ranges, n_walkers, csm)

    initialize_empty_models(ranges_dict)

    time_now = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    write_params_file(
        ranges_dict, SN_name, n_walkers, n_steps,
        csm, LumThreshold, normalization, burn_in,
        time_now, res_dir,
        fitting_type=fitting_type,
        fitting_mode=fitting_mode,
        fitting_stage=fitting_stage,
        nonuniform_priors=nonuniform_priors
    )

    sampler = emcee.EnsembleSampler(n_walkers, n_params, log_posterior,
                                    args=[data, ranges_dict, fitting_type, csm, LumThreshold, normalization, nonuniform_priors])
    sampler.run_mcmc(init_guesses, n_steps)
    # Save log-posterior values in walker-major order
    log_posteriors = sampler.get_log_prob().T.flatten()
    df = pd.DataFrame(log_posteriors, columns=["log_posterior"])
    output_file = os.path.join(res_dir, "log_posteriors.csv")
    df.to_csv(output_file, index=False)
    return sampler


def initialize_empty_models(ranges_dict):
    mod.initialize_empty_models_dict(models, ranges_dict)
