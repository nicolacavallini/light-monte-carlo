import numpy as np

import matplotlib.pyplot as plt

import tools as tls

def get_phase_function(g):
    return lambda x: 1/(2*np.pi)*(1-g**2)/(1+g**2-2*g*np.cos(x))

def test_phase_function():
    sample_size = 2**20
    scattering_anisotropy = .9
    n_bins = 2**7

    xi = np.random.uniform(size=sample_size)
    xi_bins = np.linspace(0,1,n_bins+1)
    
    xi_counts, bin_edges = np.histogram(xi, bins=xi_bins)

    integral = np.sum(xi_counts * np.diff(xi_bins))

    counts_normalized = xi_counts / integral

    theta_bins = np.linspace(-np.pi,np.pi,n_bins+1)
    
    theta_tilde = tls.scattering_inversion_hg(scattering_anisotropy,xi)

    theta_counts, bin_edges = np.histogram(theta_tilde, bins=theta_bins)

    integral = np.sum(xi_counts * np.diff(theta_bins))

    theta_counts_normalized = theta_counts / integral

    fig, ax = plt.subplots()

    ax.bar(.5*(theta_bins[:-1]+theta_bins[1:]),theta_counts_normalized,width=1/n_bins, edgecolor='black')

    hg = get_phase_function(scattering_anisotropy)

    ax.plot(.5*(theta_bins[:-1]+theta_bins[1:]), hg(.5*(theta_bins[:-1]+theta_bins[1:])), '-C1', linewidth=2)

    plt.show()

def test_eponential_sampling():

    sample_size = 2**23
    scattering_coefficient = 4. #[m^-1]
    avg_free_path = 1./scattering_coefficient

    free_path = np.random.exponential(scale=avg_free_path, size=sample_size)

    print(np.mean(free_path))
          

    n_bins = 2**7
    bins = np.linspace(0,5*avg_free_path,n_bins+1)


    counts, bin_edges = np.histogram(free_path, bins=bins)

    integral = np.sum(counts * np.diff(bins))

    fig, ax = plt.subplots()

    ax.bar(.5*(bins[:-1]+bins[1:]),counts/integral,width=5*avg_free_path/n_bins, edgecolor='black')

    plt.show()


if __name__ == "__main__":

    #test_eponential_sampling()
    test_phase_function()

