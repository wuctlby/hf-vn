"""Draw the mass fit and its background-subtracted spectrum."""
import matplotlib.pyplot as plt

from utils_label import mass_axis_label, particle_pt_label


def write_fit_plots(fitter, mass_pages, residual_pages, particle, low, high, selection_label):
    title = particle_pt_label(particle, low, high)
    if selection_label:
        title += "\n" + selection_label
    mass_label = mass_axis_label(particle)

    mass, mass_error = fitter.get_mass(0)
    sigma, sigma_error = fitter.get_sigma(0)
    signal, signal_error = fitter.get_raw_yield(0)
    width = f"{1000 * sigma:.1f}"
    if sigma_error:
        width += rf" \pm {1000 * sigma_error:.1f}"
    summary = (
        rf"$\mu = {1000 * mass:.1f} \pm {1000 * mass_error:.1f}$ MeV/$c^2$"
        rf"     $\sigma = {width}$ MeV/$c^2$" "\n"
        rf"$S = {signal:.0f} \pm {signal_error:.0f}$"
        rf"     $\chi^2$/ndf $= {fitter.get_chi2():.1f}/{fitter.get_ndf()}$"
    )

    figure, axis = fitter.plot_mass_fit(style="ATLAS", figsize=(10, 8),
                                        axis_title=mass_label, legend_loc="upper right")
    axis.set_title(title, loc="left", fontsize=15)
    figure.text(0.12, 0.02, summary, fontsize=14)
    figure.tight_layout(rect=(0, 0.1, 1, 1))
    mass_pages.savefig(figure)
    plt.close(figure)

    figure, axis = fitter.plot_raw_residuals(style="ATLAS", figsize=(10, 8), axis_title=mass_label)
    axis.set_title(title, loc="left", fontsize=15)
    figure.tight_layout()
    residual_pages.savefig(figure)
    plt.close(figure)
