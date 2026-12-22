import os
from matplotlib import pyplot as plt
import plot_snec_fits as pltsn
import sys, getopt
import datetime
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

time_now = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")


def plot_single(fig_type, model_path, ax):
    ax, likeli = pltsn.plot_result_fit(model_path, fig_type, ax)
    ax.set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=14)
    if fig_type == 'lum':
        ax.set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=14)
    if fig_type == 'veloc':
        ax.set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=14)
    if fig_type == 'mag':
        ax.set_ylabel('Absolute Magnitude', fontsize=14)
    plt.tight_layout()
    return ax, likeli


def composite_plot(SN_name, fig_type, fitting_type, csm, normalization, LumThreshold, results_dir, output_dir):
    fig_types = fig_type.split("-")
    model_name = SN_name + '_' + fitting_type + '_csm-' + csm + '_normalized' + str(normalization)\
                 + '_TreshLum' + str(LumThreshold)
    model_path = os.path.join(results_dir, model_name)
    num_subplots = len(fig_types)
    fig, axs = plt.subplots(num_subplots, figsize=(10, num_subplots*7))
    if num_subplots > 1:
        for i, f in enumerate(fig_types):
            axs[i], likeli = plot_single(f, model_path, axs[i])
            pltsn.add_likelihood_to_file(model_name, f, likeli, output_dir)
    else:
        axs, likeli = plot_single(fig_type, model_path, axs)
        pltsn.add_likelihood_to_file(model_name, fig_type, likeli, output_dir)
    fig.savefig(os.path.join(output_dir, model_name + '_' + str(fig_type) + '_plot.pdf'))


def corner_plot(SN_name, fitting_type, csm, normalization, LumThreshold, results_dir, output_dir):
    model_name = SN_name + '_' + fitting_type + '_csm-' + csm + '_normalized' + str(normalization) \
                 + '_TreshLum' + str(LumThreshold)
    model_path = os.path.join(results_dir, model_name)
    legend_labels = {
        'with': 'SNEmcee with CSM',
        'without': 'SNEmcee without CSM',
        'twostep': 'SNEmcee two-step',
        'twostep-carryover': 'SNEmcee two-step with carryover'
    }
    legend_label = legend_labels[csm]
    pltsn.overlay_corner_plot([model_path], output_dir,
                              [legend_label], model_name)

def chain_plots(SN_name, fitting_type, csm, normalization, LumThreshold, results_dir, output_dir):
    model_name = SN_name + '_' + fitting_type + '_csm-' + csm + '_normalized' + str(normalization) \
                 + '_TreshLum' + str(LumThreshold)
    model_path = os.path.join(results_dir, model_name)
    chain_output_dir = os.path.join(output_dir, model_name + '_walkers')
    os.makedirs(chain_output_dir, exist_ok=True)

    pltsn.chain_plots(model_path, chain_output_dir)


def lum_wCSM_vs_woCSM(SN_name, fitting_type, normalization, LumThreshold, results_dir, output_dir):
    fig, axs = plt.subplots(1, 2, sharey='row', figsize=(12, 5))    #default figsize=(20, 12))  (12, 6)/(10, 4)) (12, 5))

    lum_csmTrue_name = SN_name + '_' + fitting_type + '_csm-with' + '_normalized' + str(normalization) \
                 + '_TreshLum' + str(LumThreshold)
    lum_csmTrue_path = os.path.join(results_dir, lum_csmTrue_name)

    lum_csmFalse_name = SN_name + '_' + fitting_type + '_csm-without' + '_normalized' + str(normalization) \
                       + '_TreshLum' + str(LumThreshold)
    lum_csmFalse_path = os.path.join(results_dir, lum_csmFalse_name)

    axs[0], likeli = pltsn.plot_result_fit(lum_csmTrue_path, 'lum', axs[0])
    pltsn.add_likelihood_to_file(lum_csmTrue_name, 'lum', likeli, output_dir)
    axs[1], likeli = pltsn.plot_result_fit(lum_csmFalse_path, 'lum', axs[1])
    pltsn.add_likelihood_to_file(lum_csmFalse_name, 'lum', likeli, output_dir)

    axs[0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=14)  #fontsize=16/14
    axs[0].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=14)    #fontsize=16
    axs[1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=14)   #fontsize=16
    axs[0].yaxis.set_label_coords(-0.11, 0.5)
    axs[1].yaxis.set_label_coords(-0.11, 0.5)
    ##########
    # Enlarge x and y ticks for all subplots
    for ax in axs:
        ax.tick_params(axis='both', which='major', labelsize=13)    #fontsize=13
        ax.tick_params(axis='both', which='minor', labelsize=13)    #fontsize=13

    ################################################
    plt.ylim(40.5, 44)  # sondos added
    #plt.ylim(40.4, 42.4)
    ################################################
    plt.tight_layout()
    suffix = '_' + fitting_type + '_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold)
    fig.savefig(os.path.join(output_dir, SN_name + '_lum_csm_comparison' + suffix + '.pdf'))
    pltsn.overlay_corner_plot([lum_csmFalse_path, lum_csmTrue_path], output_dir,
                                       ['SNEmcee without CSM', 'SNEmcee with CSM'], SN_name + '_lum_csm_comparison' + suffix)
    ################################################
    #axs[0].get_legend().remove()  # sondos added, the values should be in tables not  legend
    #axs[1].get_legend().remove()  # remove the values in the legend - the values should be in tables
    #axs[0].set_title('With CSM', fontsize=16)  # added title
    #axs[1].set_title('Without CSM', fontsize=16)  # added title
    ################################################
    #to see the values you need to delets this:

    # Adding legends
    axs[0].scatter([], [], color='black', label= SN_name)  #'SN2020bij')     SN_name)
    axs[0].plot([], [], color='purple', label="SNEmcee with CSM")
    axs[0].legend(fontsize=13, loc='upper right')     #fontsize=14/12
    axs[1].scatter([], [], color='black', label= SN_name)  #'SN2020bij')     SN_name)
    axs[1].plot([], [], color='purple', label="SNEmcee without CSM")
    axs[1].legend(fontsize=13, loc='upper right')     #fontsize=14/12

    axs[0].legend(fontsize=13, loc='upper right')     #fontsize=14/12
    axs[1].legend(fontsize=13, loc='upper right')     #fontsize=14/12

    fig.savefig(os.path.join(output_dir, SN_name + '_lum_csm_comparison_final' + suffix + '.pdf'))
    return fig


def lum_vs_lum_veloc_vs_lum_veloc_normalized(SN_name, csm, LumThreshold, results_dir, output_dir):
    fig, axs = plt.subplots(2, 3, sharey='row', figsize=(20, 10), gridspec_kw={'height_ratios': [2, 1.3]})

    lum_name = SN_name + '_lum_csm-' + csm + '_normalizedFalse_TreshLum' + str(LumThreshold)
    lum_path = os.path.join(results_dir, lum_name)
    lum_veloc_name = SN_name + '_lum-veloc_csm-' + csm + '_normalizedFalse_TreshLum' + str(LumThreshold)
    lum_veloc_path = os.path.join(results_dir, lum_veloc_name)
    lum_veloc_normalized_name = SN_name + '_lum-veloc_csm-' + csm + '_normalizedTrue_TreshLum' + str(LumThreshold)
    lum_veloc_normalized_path = os.path.join(results_dir, lum_veloc_normalized_name)

    axs[0, 0], likeli = pltsn.plot_result_fit(lum_path, 'lum', axs[0, 0])
    pltsn.add_likelihood_to_file(lum_name, 'lum', likeli, output_dir)
    axs[0, 1], likeli = pltsn.plot_result_fit(lum_veloc_path, 'lum', axs[0, 1])
    pltsn.add_likelihood_to_file(lum_veloc_name, 'lum', likeli, output_dir)
    axs[0, 2], likeli = pltsn.plot_result_fit(lum_veloc_normalized_path, 'lum', axs[0, 2])
    pltsn.add_likelihood_to_file(lum_veloc_normalized_name, 'lum', likeli, output_dir)
    axs[1, 0], likeli = pltsn.plot_result_fit(lum_path, 'veloc', axs[1, 0])
    pltsn.add_likelihood_to_file(lum_name, 'veloc', likeli, output_dir)
    axs[1, 1], likeli = pltsn.plot_result_fit(lum_veloc_path, 'veloc', axs[1, 1])
    pltsn.add_likelihood_to_file(lum_veloc_name, 'veloc', likeli, output_dir)
    axs[1, 2], likeli = pltsn.plot_result_fit(lum_veloc_normalized_path, 'veloc', axs[1, 2])
    pltsn.add_likelihood_to_file(lum_veloc_normalized_name, 'veloc', likeli, output_dir)

    axs[0, 0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=20)
    axs[1, 0].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=20)
    axs[1, 0].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[1, 1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)   #(lum_veloc)
    axs[1, 2].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)    #(lum_veloc_normalized)
    axs[0, 0].yaxis.set_label_coords(-0.11, 0.5)
    axs[1, 0].yaxis.set_label_coords(-0.11, 0.5)

    # Set y-axis limits
    axs[0, 0].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1, 0].set_ylim(3000, 11500)  # Velocity

    # Enlarge x and y ticks
    for ax_row in axs:
        for ax in ax_row:
            ax.tick_params(axis='both', which='major', labelsize=16)  # Enlarge tick labels for both axes
            ax.tick_params(axis='both', which='minor', labelsize=14)  # Optional for minor ticks

    plt.tight_layout()
    suffix = '_csm-' + csm + '_TreshLum' + str(LumThreshold)

    fig.savefig(os.path.join(output_dir, SN_name + '_lum_veloc_comparison' + suffix + '.pdf'))

    pltsn.overlay_corner_plot([lum_path, lum_veloc_path, lum_veloc_normalized_path], output_dir,
                                       ['lum', 'lum+veloc, not normalized', 'lum+veloc, normalized'], SN_name + '_lum_veloc_comparison' + suffix)
    ################################################
    axs[0,0].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0,0].plot([], [], color='purple', label="lum")
    axs[0,1].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0,1].plot([], [], color='purple', label="lum+veloc")
    axs[0,2].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0,2].plot([], [], color='purple', label="lum+veloc, normalized")

    axs[0,0].legend(fontsize=18, loc='upper right')
    axs[0,1].legend(fontsize=18, loc='upper right')
    axs[0,2].legend(fontsize=18, loc='upper right')
    fig.savefig(os.path.join(output_dir, SN_name + '_lum_veloc_comparison_final' + suffix + '.pdf'))

    return fig




def lum_veloc_vs_mag_veloc(SN_name, csm, normalization, LumThreshold, results_dir, output_dir):
    fig, axs = plt.subplots(3, 2, figsize=(14, 14), gridspec_kw={'height_ratios': [2,2,1.3]})
    #fig, axs = plt.subplots(3, 2, figsize=(12, 10), gridspec_kw={'height_ratios': [1.5,1.5,1]})


    lum_veloc_name = SN_name + '_lum-veloc_csm-' + csm + '_normalized' + str(normalization) \
                     + '_TreshLum' + str(LumThreshold)
    lum_veloc_path = os.path.join(results_dir, lum_veloc_name)
    mag_veloc_name = SN_name + '_mag-veloc_csm-' + csm + '_normalized' + str(normalization) \
                     + '_TreshLum' + str(LumThreshold)
    mag_veloc_path = os.path.join(results_dir, mag_veloc_name)

    axs[0, 0], likeli = pltsn.plot_result_fit(lum_veloc_path, 'lum', axs[0, 0])
    pltsn.add_likelihood_to_file(lum_veloc_name, 'lum', likeli, output_dir)
    axs[0, 1], likeli = pltsn.plot_result_fit(mag_veloc_path, 'lum', axs[0, 1])
    pltsn.add_likelihood_to_file(mag_veloc_name, 'lum', likeli, output_dir)
    axs[1, 0], likeli = pltsn.plot_result_fit(lum_veloc_path, 'mag', axs[1, 0])
    pltsn.add_likelihood_to_file(lum_veloc_name, 'mag', likeli, output_dir)
    axs[1, 1], likeli = pltsn.plot_result_fit(mag_veloc_path, 'mag', axs[1, 1])
    pltsn.add_likelihood_to_file(mag_veloc_name, 'mag', likeli, output_dir)
    axs[2, 0], likeli = pltsn.plot_result_fit(lum_veloc_path, 'veloc', axs[2, 0])
    pltsn.add_likelihood_to_file(lum_veloc_name, 'veloc', likeli, output_dir)
    axs[2, 1], likeli = pltsn.plot_result_fit(mag_veloc_path, 'veloc', axs[2, 1])
    pltsn.add_likelihood_to_file(mag_veloc_name, 'veloc', likeli, output_dir)

    # Set y-axis limits
    axs[0, 0].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1, 0].set_ylim(-8, -19)  # Magnitudes
    axs[2, 0].set_ylim(3000, 10500)  # Velocity
    axs[0, 1].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1, 1].set_ylim(-8, -19)  # Magnitudes
    axs[2, 1].set_ylim(3000, 10500)  # Velocity

    axs[0, 0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=20)
    axs[1, 0].set_ylabel('Absolute Magnitude', fontsize=20)
    axs[2, 0].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=20)
    axs[2, 0].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[2, 1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[0,0].yaxis.set_label_coords(-0.11, 0.5)
    axs[1,0].yaxis.set_label_coords(-0.11, 0.5)
    axs[2,0].yaxis.set_label_coords(-0.11, 0.5)

    # Enlarge x and y ticks
    for ax_row in axs:
        for ax in ax_row:
            ax.tick_params(axis='both', which='major', labelsize=16)
            ax.tick_params(axis='both', which='minor', labelsize=14)

    plt.tight_layout()
    suffix = '_csm-' + csm + '_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold)

    fig.savefig(os.path.join(output_dir, SN_name + '_lum-veloc_mag-veloc_comparison' + suffix + '.pdf'))

    pltsn.overlay_corner_plot([lum_veloc_path, mag_veloc_path], output_dir,
                                       ['lum+veloc', 'mag+veloc'],
                                       SN_name + '_lum-veloc_mag-veloc_comparison' + suffix)
    ################################################
    axs[0, 0].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0, 0].plot([], [], color='purple', label="lum+veloc")
    axs[0, 1].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0, 1].plot([], [], color='purple', label="mag+veloc")

    axs[0, 0].legend(fontsize=18, loc='upper right')
    axs[0, 1].legend(fontsize=18, loc='upper right')
    axs[1, 0].legend(fontsize=12, loc='upper right')
    axs[1, 1].legend(fontsize=12, loc='upper right')
    fig.savefig(os.path.join(output_dir, SN_name + '_lum-veloc_mag-veloc_comparison_final' + suffix + '.pdf'))
    return fig




def lum_mag_veloc_Tthresh(SN_name, csm, normalization, results_dir, output_dir):
    #fig, axs = plt.subplots(3, 2, figsize=(14, 14), gridspec_kw={'height_ratios': [2,2,1.3]})
    fig, axs = plt.subplots(6, 2, figsize=(15, 21))

    lum_veloc_threshTrue_name = SN_name + '_lum-veloc_csm-' + csm + '_normalized' + str(normalization) \
                     + '_TreshLumTrue'
    lum_veloc_threshTrue_path = os.path.join(results_dir, lum_veloc_threshTrue_name)
    mag_veloc_threshTrue_name = SN_name + '_mag-veloc_csm-' + csm + '_normalized' + str(normalization) \
                     + '_TreshLumTrue'
    mag_veloc_threshTrue_path = os.path.join(results_dir, mag_veloc_threshTrue_name)

    lum_veloc_threshFalse_name = SN_name + '_lum-veloc_csm-' + csm + '_normalized' + str(normalization) \
                                + '_TreshLumFalse'
    lum_veloc_threshFalse_path = os.path.join(results_dir, lum_veloc_threshFalse_name)
    mag_veloc_threshFalse_name = SN_name + '_mag-veloc_csm-' + csm + '_normalized' + str(normalization) \
                                + '_TreshLumFalse'
    mag_veloc_threshFalse_path = os.path.join(results_dir, mag_veloc_threshFalse_name)


    axs[0, 0], likeli = pltsn.plot_result_fit(lum_veloc_threshTrue_path, 'lum', axs[0, 0])
    pltsn.add_likelihood_to_file(lum_veloc_threshTrue_name, 'lum', likeli, output_dir)
    axs[0, 1], likeli = pltsn.plot_result_fit(mag_veloc_threshTrue_path, 'lum', axs[0, 1])
    pltsn.add_likelihood_to_file(mag_veloc_threshTrue_name, 'lum', likeli, output_dir)
    axs[1, 0], likeli = pltsn.plot_result_fit(lum_veloc_threshTrue_path, 'mag', axs[1, 0])
    pltsn.add_likelihood_to_file(lum_veloc_threshTrue_name, 'mag', likeli, output_dir)
    axs[1, 1], likeli = pltsn.plot_result_fit(mag_veloc_threshTrue_path, 'mag', axs[1, 1])
    pltsn.add_likelihood_to_file(mag_veloc_threshTrue_name, 'mag', likeli, output_dir)
    axs[2, 0], likeli = pltsn.plot_result_fit(lum_veloc_threshTrue_path, 'veloc', axs[2, 0])
    pltsn.add_likelihood_to_file(lum_veloc_threshTrue_name, 'veloc', likeli, output_dir)
    axs[2, 1], likeli = pltsn.plot_result_fit(mag_veloc_threshTrue_path, 'veloc', axs[2, 1])
    pltsn.add_likelihood_to_file(mag_veloc_threshTrue_name, 'veloc', likeli, output_dir)

    axs[3, 0], likeli = pltsn.plot_result_fit(lum_veloc_threshFalse_path, 'lum', axs[3, 0])
    pltsn.add_likelihood_to_file(lum_veloc_threshFalse_name, 'lum', likeli, output_dir)
    axs[3, 1], likeli = pltsn.plot_result_fit(mag_veloc_threshFalse_path, 'lum', axs[3, 1])
    pltsn.add_likelihood_to_file(mag_veloc_threshFalse_name, 'lum', likeli, output_dir)
    axs[4, 0], likeli = pltsn.plot_result_fit(lum_veloc_threshFalse_path, 'mag', axs[4, 0])
    pltsn.add_likelihood_to_file(lum_veloc_threshFalse_name, 'mag', likeli, output_dir)
    axs[4, 1], likeli = pltsn.plot_result_fit(mag_veloc_threshFalse_path, 'mag', axs[4, 1])
    pltsn.add_likelihood_to_file(mag_veloc_threshFalse_name, 'mag', likeli, output_dir)
    axs[5, 0], likeli = pltsn.plot_result_fit(lum_veloc_threshFalse_path, 'veloc', axs[5, 0])
    pltsn.add_likelihood_to_file(lum_veloc_threshFalse_name, 'veloc', likeli, output_dir)
    axs[5, 1], likeli = pltsn.plot_result_fit(mag_veloc_threshFalse_path, 'veloc', axs[5, 1])
    pltsn.add_likelihood_to_file(mag_veloc_threshFalse_name, 'veloc', likeli, output_dir)

    # Set y-axis limits
    axs[0, 0].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1, 0].set_ylim(-8, -18)  # Magnitudes
    axs[2, 0].set_ylim(3000, 10500)  # Velocity
    axs[0, 1].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1, 1].set_ylim(-8, -18)  # Magnitudes
    axs[2, 1].set_ylim(3000, 10500)  # Velocity

    axs[0, 0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=20)
    axs[1, 0].set_ylabel('Absolute Magnitude', fontsize=20)
    axs[2, 0].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=20)
    axs[2, 0].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[2, 1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)

    axs[3, 0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=20)
    axs[4, 0].set_ylabel('Absolute Magnitude', fontsize=20)
    axs[5, 0].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=20)
    axs[5, 0].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[5, 1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)


    plt.tight_layout()
    suffix = '_csm-' + csm + '_normalized' + str(normalization)

    fig.savefig(
        os.path.join(output_dir, SN_name + '_lum-veloc_mag-veloc_comparison_TreshLumComparison' + suffix + '.pdf'))

    return fig



def lum_veloc_onestep_vs_twostep(SN_name, normalization, LumThreshold, results_dir, output_dir):
    fig, axs = plt.subplots(2, 3, sharey='row', figsize=(20, 10), gridspec_kw={'height_ratios': [2, 1.3]})
    onestep_name = SN_name + '_lum-veloc_csm-with_normalized' \
                   + str(normalization) + '_TreshLum' + str(LumThreshold)
    onestep_path = os.path.join(results_dir, onestep_name)
    twostep_priorNone_name = SN_name + '_lum-veloc_csm-twostep_normalized' \
                             + str(normalization) + '_TreshLum' + str(LumThreshold)
    twostep_priorNone_path = os.path.join(results_dir, twostep_priorNone_name)
    twostep_priorTrue_name = SN_name + '_lum-veloc_csm-twostep-carryover_normalized' \
                             + str(normalization) + '_TreshLum' + str(LumThreshold)
    twostep_priorTrue_path = os.path.join(results_dir, twostep_priorTrue_name)

    axs[0, 0], likeli = pltsn.plot_result_fit(onestep_path, 'lum', axs[0, 0])
    pltsn.add_likelihood_to_file(onestep_name, 'lum', likeli, output_dir)
    axs[0, 1], likeli = pltsn.plot_result_fit(twostep_priorNone_path, 'lum', axs[0, 1])
    pltsn.add_likelihood_to_file(twostep_priorNone_name, 'lum', likeli, output_dir)
    axs[0, 2], likeli = pltsn.plot_result_fit(twostep_priorTrue_path, 'lum', axs[0, 2])
    pltsn.add_likelihood_to_file(twostep_priorTrue_name, 'lum', likeli, output_dir)
    axs[1, 0], likeli = pltsn.plot_result_fit(onestep_path, 'veloc', axs[1, 0])
    pltsn.add_likelihood_to_file(onestep_name, 'veloc', likeli, output_dir)
    axs[1, 1], likeli = pltsn.plot_result_fit(twostep_priorNone_path, 'veloc', axs[1, 1])
    pltsn.add_likelihood_to_file(twostep_priorNone_name, 'veloc', likeli, output_dir)
    axs[1, 2], likeli = pltsn.plot_result_fit(twostep_priorTrue_path, 'veloc', axs[1, 2])
    pltsn.add_likelihood_to_file(twostep_priorTrue_name, 'veloc', likeli, output_dir)

    # Set y-axis limits
    axs[0, 0].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1, 0].set_ylim(3000, 11500)  # Velocity

    axs[0, 0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=20)
    axs[1, 0].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=20)
    axs[1, 0].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[1, 1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[1, 2].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=20)
    axs[0, 0].yaxis.set_label_coords(-0.11, 0.5)
    axs[1, 0].yaxis.set_label_coords(-0.11, 0.5)

    # Enlarge x and y ticks
    for ax_row in axs:
        for ax in ax_row:
            ax.tick_params(axis='both', which='major', labelsize=16)  # Enlarge tick labels for both axes
            ax.tick_params(axis='both', which='minor', labelsize=14)  # Optional for minor ticks

    plt.tight_layout()
    suffix = '_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold)

    fig.savefig(os.path.join(output_dir, SN_name + '_onestep_twostep_comparison' + suffix + '.pdf'))

    pltsn.overlay_corner_plot([onestep_path, twostep_priorNone_path, twostep_priorTrue_path],
                                       output_dir,
                                       ['one step', 'two step, no priors carryover', 'two step, with priors carryover'],
                                       SN_name + '_onestep_twostep_comparison' + suffix)
    ################################################
    axs[0, 0].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0, 0].plot([], [], color='purple', label="One step")
    axs[0, 1].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0, 1].plot([], [], color='purple', label="Two steps ")
    axs[0, 2].scatter([], [], color='black', label=SN_name.replace('SN', 'SN ', 1))
    axs[0, 2].plot([], [], color='purple', label="Two steps with prior carryover")

    axs[0, 0].legend(fontsize=18, loc='upper right')
    axs[0, 1].legend(fontsize=18, loc='upper right')
    axs[0, 2].legend(fontsize=18, loc='upper right')

    fig.savefig(os.path.join(output_dir, SN_name + '_onestep_twostep_comparison_final' + suffix + '.pdf'))
    return fig


def lum_veloc_vs_martinez1(SN_name, csm, normalization, LumThreshold, results_dir, output_dir):   # Single SNEmcee fit compared with Martinez et al. (2020)
    fig, axs = plt.subplots(2, 1, sharey='row', figsize=(8, 12))   #default figsize=(20, 16)
    lum_veloc_name = SN_name + '_lum-veloc_csm-' + csm + '_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold)
    lum_veloc_path = os.path.join(results_dir, lum_veloc_name)
    pltsn.plot_result_fit(lum_veloc_path, 'lum', axs[0], add_martinez=True)
    pltsn.plot_result_fit(lum_veloc_path, 'veloc', axs[1], add_martinez=True)
    axs[0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=22) #default fontsize=14
    axs[1].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=22)
    axs[1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=22)
    axs[0].yaxis.set_label_coords(-0.11, 0.5)  # Adjust x and y positions
    axs[1].yaxis.set_label_coords(-0.11, 0.5)  # Same x position for consistency
    # Set x-axis limits and enlarge x and y ticks
    for ax in axs:
        ax.set_xlim(right=175)
        ax.tick_params(axis='both', which='major', labelsize=16)  # Enlarge tick labels for both axes
        ax.tick_params(axis='both', which='minor', labelsize=12)  # Optional for minor ticks
    plt.tight_layout()
    suffix = '_csm-' + csm + '_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold)
    fig.savefig(os.path.join(output_dir, SN_name + '_martinez_comparison' + suffix + '.pdf'))
    ################################################

    # Set y-axis limits
    axs[0].set_ylim(40.5, 43.5)  # Bolometric luminosity
    axs[1].set_ylim(1800, 11000)  # Velocity

    SN_label = SN_name.replace('SN', 'SN ', 1)

    axs[0].plot([], [], color='purple', label="SNEmcee")
    axs[0].plot([], [], color='orange', label="Martinez et al. (2020) values in SNEmcee")
    axs[0].scatter([], [], color='black', label=SN_label)

    handles, labels = axs[0].get_legend_handles_labels()
    axs[0].legend(handles[-3:], labels[-3:], fontsize=18, loc='upper right')

    if axs[1].get_legend() is not None:
        axs[1].get_legend().remove()

    plt.tight_layout()
    fig.savefig(os.path.join(output_dir, SN_name + '_martinez_comparison_final' + suffix + '.pdf'))
    ################################################ adding bestfit models of martinez
    # Adding Martinez best-fit models
    models_path = os.path.join('results', 'martinez_bestfit_models', f"{SN_name}.csv")
    models = pd.read_csv(models_path)

    if 'VPH' in models.columns:  # Convert velocity from cm/s to km/s
        models['VPH'] = models['VPH'] / 1e5  # Convert from cm/s to km/s

    axs[0].plot(models['TIME'], models['LOGL'], color='green', label='Martinez et al. (2020) best-fit models')

    velocity_data = models[models['TIME'] <= 125]
    axs[1].plot(velocity_data['TIME'], velocity_data['VPH'], color='green', label='Martinez Best-fit')

    # Update the legends
    handles, labels = axs[0].get_legend_handles_labels()

    legend_dict = dict(zip(labels, handles))

    legend_labels = [
        'SNEmcee',
        'Martinez et al. (2020) values in SNEmcee',
        'Martinez et al. (2020) best-fit models',
        SN_label
    ]

    axs[0].legend(
        [legend_dict[label] for label in legend_labels],
        legend_labels,
        fontsize=18, loc='upper right'
    )
    plt.tight_layout()
    fig.savefig(os.path.join(output_dir, SN_name + '_martinez_comparison_with_bestfit' + suffix + '.pdf'))

    return fig


def lum_veloc_vs_martinez2(SN_name, results_dir, output_dir):
    fig, axs = plt.subplots(2, 2, sharey='row', figsize=(12, 8), gridspec_kw={'height_ratios': [2, 1.5]})

    # File paths for with-CSM and without-CSM
    lum_veloc_with_csm_name = SN_name + '_lum-veloc_csm-with_normalizedFalse_TreshLumFalse'
    lum_veloc_with_csm_path = os.path.join(results_dir, lum_veloc_with_csm_name)

    lum_veloc_without_csm_name = SN_name + '_lum-veloc_csm-without_normalizedFalse_TreshLumFalse'
    lum_veloc_without_csm_path = os.path.join(results_dir, lum_veloc_without_csm_name)

    # Plotting bolometric luminosity
    pltsn.plot_result_fit(lum_veloc_with_csm_path, 'lum', axs[0, 0], add_martinez=True)
    pltsn.plot_result_fit(lum_veloc_without_csm_path, 'lum', axs[0, 1], add_martinez=True)

    # Plotting velocities
    pltsn.plot_result_fit(lum_veloc_with_csm_path, 'veloc', axs[1, 0], add_martinez=True)
    pltsn.plot_result_fit(lum_veloc_without_csm_path, 'veloc', axs[1, 1], add_martinez=True)

    # Get SNEmcee values
    args_with = pltsn.get_args_from_file(lum_veloc_with_csm_path, axs[1, 0], 'veloc', add_martinez=False)
    sampler_with = args_with[2]
    ranges_with = args_with[3]
    results_text_with = pltsn.result_text_from_dict(pltsn.get_param_results_dict(sampler_with, ranges_with),
                                                    ranges_with)

    args_without = pltsn.get_args_from_file(lum_veloc_without_csm_path, axs[1, 1], 'veloc', add_martinez=False)
    sampler_without = args_without[2]
    ranges_without = args_without[3]
    results_text_without = pltsn.result_text_from_dict(pltsn.get_param_results_dict(sampler_without, ranges_without),
                                                       ranges_without)
    # Set y-axis limits
    axs[0, 0].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1, 0].set_ylim(3000, 11500)  # Velocity

    # Labels for each subplot
    axs[0, 0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=16)
    axs[1, 0].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=16)
    axs[1, 0].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=16)
    axs[1, 1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=16)

    axs[0, 0].yaxis.set_label_coords(-0.11, 0.5)  # Adjust x and y positions
    axs[1, 0].yaxis.set_label_coords(-0.11, 0.5)  # Same x position for consistency

    # Set x-axis limits and enlarge ticks for all subplots
    for ax_row in axs:
        for ax in ax_row:
            ax.set_xlim(right=175)
            ax.tick_params(axis='both', which='major', labelsize=12)
            ax.tick_params(axis='both', which='minor', labelsize=12)

    # Adding legends
    axs[0, 0].scatter([], [], color='black', label=SN_name)
    axs[0, 0].plot([], [], color='purple', label="SNEmcee with CSM")
    axs[0, 0].plot([], [], color='orange', label="Martinez et al. (2020) values in SNEmcee")
    axs[0, 0].legend(fontsize=14, loc='upper right')

    axs[0, 1].scatter([], [], color='black', label=SN_name)
    axs[0, 1].plot([], [], color='purple', label="SNEmcee without CSM")
    axs[0, 1].plot([], [], color='orange', label="Martinez et al. (2020) values in SNEmcee")
    axs[0, 1].legend(fontsize=14, loc='upper right')

    # Adding Martinez best-fit models
    models_path = os.path.join('results', 'martinez_bestfit_models', f"{SN_name}.csv")
    models = pd.read_csv(models_path)

    if 'VPH' in models.columns:
        models['VPH'] = models['VPH'] / 1e5  # Convert from cm/s to km/s

    axs[0,0].plot(models['TIME'], models['LOGL'], color='green', label='Martinez et al. (2020) best-fit models')
    axs[0,1].plot(models['TIME'], models['LOGL'], color='green', label='Martinez et al. (2020) best-fit models')
    axs[0, 0].legend(fontsize=14, loc='upper right')
    axs[0, 1].legend(fontsize=14, loc='upper right')

    velocity_data = models[models['TIME'] <= 125]
    axs[1, 0].plot(velocity_data['TIME'], velocity_data['VPH'], color='green', label='Martinez Best-fit')
    axs[1, 1].plot(velocity_data['TIME'], velocity_data['VPH'], color='green', label='Martinez Best-fit')

    # SNEmcee values in bottom panels
    axs[1, 0].legend(handles=[Line2D([0], [0], color='purple', label=results_text_with)], fontsize=10, loc='upper right')
    axs[1, 1].legend(handles=[Line2D([0], [0], color='purple', label=results_text_without)], fontsize=10, loc='upper right')

    plt.tight_layout()
    fig.savefig(os.path.join('figures', output_dir, SN_name + '_martinez_comparison_with_bestfit5.pdf'))

    axs[1, 0].get_legend().remove()
    axs[1, 1].get_legend().remove()
    fig.savefig(os.path.join('figures', output_dir, SN_name + '_martinez_comparison_with_bestfi6.pdf'))

    return fig


def lum_veloc_vs_martinez3(SN_name, normalization, LumThreshold, results_dir, output_dir):   #paper
    import os
    import pandas as pd
    import matplotlib.pyplot as plt

    # Create subplots: 2 stacked vertically
    fig, axs = plt.subplots(2, 1, sharex=True, figsize=(10, 12), gridspec_kw={'height_ratios': [2, 1.5]})

    # Use the same colors as in the corner plot
    cmap = plt.cm.get_cmap('jet', 2)
    without_csm_color = cmap(0)
    with_csm_color = cmap(1)

    # File paths for with-CSM and without-CSM
    lum_veloc_with_csm_name = SN_name + '_lum-veloc_csm-with_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold)
    lum_veloc_with_csm_path = os.path.join(results_dir, lum_veloc_with_csm_name)

    lum_veloc_without_csm_name = SN_name + '_lum-veloc_csm-without_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold)
    lum_veloc_without_csm_path = os.path.join(results_dir, lum_veloc_without_csm_name)

    # Plotting bolometric luminosity with CSM
    n_before = len(axs[0].lines)
    pltsn.plot_result_fit(lum_veloc_with_csm_path, 'lum', axs[0], add_martinez=True)
    with_csm_lum_lines = axs[0].lines[n_before:]

    # Set the SNEmcee with-CSM models to the same red as in the corner plot
    for line in with_csm_lum_lines:
        if line.get_color() == 'purple':
            line.set_color(with_csm_color)
            line.set_linestyle('-')

    # Plotting bolometric luminosity without CSM
    n_before = len(axs[0].lines)
    pltsn.plot_result_fit(lum_veloc_without_csm_path, 'lum', axs[0], add_martinez=False, plot_data=False)
    without_csm_lum_lines = axs[0].lines[n_before:]

    # Set the SNEmcee without-CSM models to the same blue as in the corner plot
    for line in without_csm_lum_lines:
        if line.get_color() == 'purple':
            line.set_color(without_csm_color)
            line.set_linestyle('-')

    # Plotting velocities with CSM
    n_before = len(axs[1].lines)
    pltsn.plot_result_fit(lum_veloc_with_csm_path, 'veloc', axs[1], add_martinez=True)
    with_csm_veloc_lines = axs[1].lines[n_before:]

    # Set the SNEmcee with-CSM models to the same red as in the corner plot
    for line in with_csm_veloc_lines:
        if line.get_color() == 'purple':
            line.set_color(with_csm_color)
            line.set_linestyle('-')

    # Plotting velocities without CSM
    n_before = len(axs[1].lines)
    pltsn.plot_result_fit(lum_veloc_without_csm_path, 'veloc', axs[1], add_martinez=False, plot_data=False)
    without_csm_veloc_lines = axs[1].lines[n_before:]

    # Set the SNEmcee without-CSM models to the same blue as in the corner plot
    for line in without_csm_veloc_lines:
        if line.get_color() == 'purple':
            line.set_color(without_csm_color)
            line.set_linestyle('-')

    # Set y-axis limits
    axs[0].set_ylim(41, 43.5)  # Bolometric luminosity
    axs[1].set_ylim(3000, 11500)  # Velocity

    # Add labels
    axs[0].set_ylabel('Log Bolometric Luminosity (erg ${s}^{-1}$)', fontsize=22)
    axs[1].set_ylabel('Expansion Velocity (km ${s}^{-1}$)', fontsize=22)
    axs[1].set_xlabel('Rest-Frame Days Relative to Explosion', fontsize=22)

    axs[0].yaxis.set_label_coords(-0.11, 0.5)
    axs[1].yaxis.set_label_coords(-0.11, 0.5)

    # Enlarge x and y ticks for both subplots
    for ax in axs:
        ax.set_xlim(right=175)
        ax.tick_params(axis='both', which='major', labelsize=16)
        ax.tick_params(axis='both', which='minor', labelsize=14)

    # Adding Martinez et al. (2020) best-fit models
    models_path = os.path.join('results', 'martinez_bestfit_models', f"{SN_name}.csv")
    models = pd.read_csv(models_path)

    if 'VPH' in models.columns:
        models['VPH'] = models['VPH'] / 1e5  # Convert from cm/s to km/s

    axs[0].plot(models['TIME'], models['LOGL'], color='green', label='_nolegend_')

    velocity_data = models[models['TIME'] <= 125]
    axs[1].plot(velocity_data['TIME'], velocity_data['VPH'], color='green', label='_nolegend_')

    # Add space between SN and the year for the legend
    SN_label = SN_name.replace('SN', 'SN ', 1)

    # Adding legend
    axs[0].plot([], [], color=with_csm_color, linestyle='-', label='SNEmcee with CSM')
    axs[0].plot([], [], color=without_csm_color, linestyle='-', label='SNEmcee without CSM')
    axs[0].plot([], [], color='orange', label='Martinez et al. (2020) values in SNEmcee')
    axs[0].plot([], [], color='green', label='Martinez et al. (2020) best-fit models')
    axs[0].scatter([], [], color='black', label=SN_label + ' data (Martinez et al. 2020)')
    handles, labels = axs[0].get_legend_handles_labels()
    axs[0].legend(handles[-5:], labels[-5:], fontsize=16, loc='upper right')

    # Remove bottom legend
    if axs[1].get_legend() is not None:
        axs[1].get_legend().remove()

    plt.tight_layout()

    # Save final figure
    fig.savefig(os.path.join(output_dir, SN_name + '_martinez_comparison_with_bestfit_normalized' + str(normalization) + '_TreshLum' + str(LumThreshold) + '.pdf'))
    return fig


def main(argv):
    SN_name = ''
    n_steps = 500
    type_fig = 'lum'
    output_dir = 'output_' + time_now
    fitting_type = 'lum'
    csm = 'without'
    normalization = False
    LumThreshold = False

    arg_help = '{0} -S <SN name> -s <number of steps> -f <figure_type> -o <output directory> -t <fitting type> -c <csm> -n <normalization> -l <luminosity threshold>\n'\
               '\nargs:\n' \
               '-S SN name [required. for example: SN2020bij]\n' \
               '-s number of steps = <int> [default: 500]\n' \
               '-f figure type = single fit-type plots: lum/veloc/mag [or any combination of those, separated by -] ' \
               'OR walkers OR corner OR comparison plots: ' \
               'csm_comparison/lum-mag-veloc_comparison/lum-mag-veloc-Tthresh_comparison/' \
               'lum-veloc-normalized_comparison/lum-veloc-twostep_comparison/' \
               'martinez_comparison/martinez_single_comparison [default: lum]\n' \
               '-o output directory name = <str> [default: output_<current time>]\n' \
               '-t fitting_type = lum, veloc, mag, lum-veloc, mag-veloc, lum-mag, lum-veloc-mag [default: lum] \n' \
               '-c csm = with, without, twostep, twostep-carryover [default: without] \n' \
               '-n normalization = True, False [default: False] \n' \
               '-l luminosity_threshold = True, False [default: False] \n' \
               ''.format(argv[0])
    try:
        opts, args = getopt.getopt(argv[1:], "hS:s:f:o:t:c:l:n:",
                                   ["help", "SN_name=", "steps=", "figure_type=", "output_dir=",
                                    "fitting_type=", "csm=", "normalization=", "luminosity_threshold="])
    except getopt.GetoptError as err:
        print("Error:", err)
        print(arg_help)
        sys.exit(2)
    if args:
        print("Error: unexpected arguments:", ' '.join(args))
        sys.exit(2)
    for opt, arg in opts:
        if opt in ("-h", "--help"):
            print(arg_help)
            sys.exit(0)
        elif opt in ("-S", "--SN_name"):
            SN_name = arg
        elif opt in ("-s", "--steps"):
            try:
                n_steps = int(arg)
            except ValueError:
                print("Error: number of steps (-s) must be an integer.")
                sys.exit(2)
        elif opt in ("-f", "--figure_type"):
            type_fig = arg
        elif opt in ("-o", "--output_dir"):
            output_dir = arg
        elif opt in ("-t", "--fitting_type"):
            fitting_type = arg
        elif opt in ("-c", "--csm"):
            csm = arg
        elif opt in ("-n", "--normalization"):
            if arg.lower() not in ["true", "false"]:
                print("Error: normalization (-n) must be True or False.")
                sys.exit(2)
            normalization = arg.lower() == "true"

        elif opt in ("-l", "--luminosity_threshold"):
            if arg.lower() not in ["true", "false"]:
                print("Error: luminosity_threshold (-l) must be True or False.")
                sys.exit(2)
            LumThreshold = arg.lower() == "true"
    if not SN_name.strip():
        print("Error: SN name (-S) is required.")
        sys.exit(2)
    if n_steps <= 0:
        print("Error: number of steps (-s) must be positive.")
        sys.exit(2)
    valid_fitting_types = [
        'lum', 'veloc', 'mag',
        'lum-veloc', 'mag-veloc', 'lum-mag',
        'lum-veloc-mag'
    ]
    if fitting_type not in valid_fitting_types:
        print("Error: invalid fitting type (-t).")
        print("Valid fitting types:", ', '.join(valid_fitting_types))
        sys.exit(2)
    valid_csm_types = [
        'with', 'without',
        'twostep', 'twostep-carryover'
    ]

    if csm not in valid_csm_types:
        print("Error: invalid CSM type (-c).")
        print("Valid CSM types:", ', '.join(valid_csm_types))
        sys.exit(2)
    valid_plot_types = ['lum', 'mag', 'veloc']

    valid_special_figures = [
        'corner',
        'walkers',
        'csm_comparison',
        'lum-mag-veloc_comparison',
        'lum-mag-veloc-Tthresh_comparison',
        'lum-veloc-normalized_comparison',
        'lum-veloc-twostep_comparison',
        'martinez_comparison',
        'martinez_single_comparison'
    ]

    plot_types = type_fig.split('-')

    if type_fig not in valid_special_figures:
        if (not all(f in valid_plot_types for f in plot_types)
                or len(plot_types) != len(set(plot_types))):
            print("Error: invalid figure type (-f).")
            print(arg_help)
            sys.exit(2)
    print('SN name:', SN_name)
    print('steps:', n_steps)
    print('output directory:', output_dir)
    print('type of figure:', type_fig)
    print('fitting type:', fitting_type)
    print('csm:', csm)
    print('normalization:', normalization)
    print('luminosity threshold:', LumThreshold)

    res_dir = os.path.join('mcmc_results', output_dir, str(n_steps) + 'step')
    step_dir = os.path.join('figures', output_dir, str(n_steps) + 'step')
    os.makedirs(step_dir, exist_ok=True)

    if 'comparison' not in type_fig:
        if type_fig == 'corner':
            corner_plot(SN_name, fitting_type, csm, normalization, LumThreshold, res_dir, step_dir)
        elif type_fig == 'walkers':
            chain_plots(SN_name, fitting_type, csm, normalization, LumThreshold, res_dir, step_dir)
        else:
            composite_plot(SN_name, type_fig, fitting_type, csm, normalization, LumThreshold, res_dir, step_dir)
    elif type_fig == 'csm_comparison':
        lum_wCSM_vs_woCSM(SN_name, fitting_type, normalization, LumThreshold, res_dir, step_dir)
    elif type_fig == 'lum-mag-veloc_comparison':
        lum_veloc_vs_mag_veloc(SN_name, csm, normalization, LumThreshold, res_dir, step_dir)
    elif type_fig == 'lum-mag-veloc-Tthresh_comparison':
        lum_mag_veloc_Tthresh(SN_name, csm, normalization, res_dir, step_dir)
    elif type_fig == 'lum-veloc-normalized_comparison':
        lum_vs_lum_veloc_vs_lum_veloc_normalized(SN_name, csm, LumThreshold, res_dir, step_dir)
    elif type_fig == 'lum-veloc-twostep_comparison':
        lum_veloc_onestep_vs_twostep(SN_name, normalization, LumThreshold, res_dir, step_dir)
    elif type_fig == 'martinez_comparison':
        lum_veloc_vs_martinez3(SN_name, normalization, LumThreshold, res_dir, step_dir)
    elif type_fig == 'martinez_single_comparison':
        lum_veloc_vs_martinez1(SN_name, csm, normalization, LumThreshold, res_dir, step_dir)
    else:
        print("Error: unsupported figure type (-f):", type_fig)
        sys.exit(2)

if __name__ == "__main__":
    main(sys.argv)
    plt.close('all')
