import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

import monte_carlo_tools.c_interface as ci

from scipy.stats import expon

import matplotlib.gridspec as gridspec

from pathlib import Path

import tools as tls
import pickle

from tools import read_solution_tt
import matplotlib
font = {'size'   : 18}
matplotlib.rc('font', **font)
matplotlib.rcParams['text.usetex'] = True


def read_pde_data():

    n_dofs_ = 513
    n_dofs_rot_ = 512

    theta = 2*np.pi * np.linspace(0,1,n_dofs_rot_,endpoint=False)

    sol_tt,relative_residual = read_solution_tt(g_scattering_coefficient,scattering_coefficient,n_dofs_,n_dofs_rot_)

    x = np.linspace(-1.,1.,n_dofs_)
    y = np.linspace(-1.,1.,n_dofs_)

    return x, y, sol_tt.full().numpy(), relative_residual, theta


def normalize_data(data):
    n_dofs = data.shape[0]
    ids = [n_dofs//2 - 2,n_dofs//2 - 1, n_dofs//2, n_dofs//2 + 1, n_dofs//2 + 2]

    u_max = np.amax(data[ids])
    u_min = data[-1]

    return (data - u_min)/(u_max - u_min)



def read_motecarlo():

    n_dofs_ = 129
    ss_exp = 20

    g_string = '{:0.1f}'.format(g_scattering_coefficient).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')

    #fname = "sol_g"+g_string+"_sc"+sc_string+"_montecarlo"+"_n_grid_points"+str(n_dofs_)+".npz"
    fname = "sol_g"+g_string+"_sc"+sc_string+"_montecarlo"+"_sample_size_2pw"+str(ss_exp)+"_n_grid_points"+str(n_dofs_)+".pkl"

    print("reading: ", fname)

    with open(Path("results",fname), "rb") as f:
        data = pickle.load(f)
    
    y = np.linspace(-1,1,n_dofs_)
    

    return data, y


if __name__ == "__main__":

    g_scattering_coefficient = .9
    scattering_coefficient = 2. #[m^-1]
    #

    #scale_factor = 1./2**19
    #scale_factor = 1./2**18
    scale_factor = 1./2**16

    flux_per_section, y_mc = read_motecarlo()

    x, y_pde, u, relative_residual, theta = read_pde_data()

    delta_x = 2./(x.shape[0]-1)

    pde_sections = {}

    for sec in flux_per_section.keys():
        sec_id = int(sec//delta_x+(x.shape[0]-1)//2)
        pde_sections[sec] = np.sum(u,axis=0)[:,sec_id]
    
    #fig, ax = plt.subplots(1,5,figsize=(25,5))

    fig = plt.figure(figsize=(18,12))
    
    title = r'$g = {:0.1f}, \mu_s = {:0.1f}$'.format(g_scattering_coefficient,scattering_coefficient)

    fig.suptitle(title)

    box_width = 10
    inter_space = 2

    spec = gridspec.GridSpec(ncols=box_width*3+2*inter_space, nrows=2, figure=fig)

    
    ax00 = fig.add_subplot(spec[0,:box_width])
    ax01 = fig.add_subplot(spec[0,box_width+inter_space:2*box_width+inter_space])
    ax02 = fig.add_subplot(spec[0,2*box_width+2*inter_space:])
    shift = 5
    ax10 = fig.add_subplot(spec[1,shift:shift+box_width])
    ax11 = fig.add_subplot(spec[1,shift+box_width+inter_space:shift+2*box_width+inter_space])
    

    ax = [ax00,ax01,ax02,ax10,ax11]
    
    _ = list(flux_per_section.keys())
    for knt, sec in enumerate(_):#enumerate([_[0],_[3]]):
        ax[knt].plot(y_pde,pde_sections[sec],'-oC0',label='PDE')
        ax[knt].plot(y_mc,flux_per_section[sec]*scale_factor,'-xC1',label='MC particles')
        ax[knt].grid()
        ax[knt].set_title(r'section $x = '+str(sec)+'$')
        #ax[knt].set_ylim([0,1.1])
        ax[knt].set_xlabel(r"$y$")
        ax[knt].set_ylabel("\# of particles/(inflow)")
    
    ax[-2].legend(bbox_to_anchor=[0.1, 1.])
    

    g_string = '{:0.1f}'.format(g_scattering_coefficient).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')

    figname = "pde_vs_mc_scarreing_coeff"+sc_string+"_anisotropy"+g_string

    plt.savefig(Path("pics",figname+'.png'), bbox_inches='tight',dpi=300)
    
    plt.show()


    