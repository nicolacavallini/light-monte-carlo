import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

import pickle

import monte_carlo_tools.c_interface as ci

from pathlib import Path

import tools as tls
import sys

if __name__ == "__main__":

    #ss_exp = 3
    #ss_exp = 23
    ss_exp = 22
    
    #ss_exp = 20
     
    sample_size = 2**ss_exp
    n_steps = 20
    #n_steps = 2
    particles_left_inbox = 1e-3
    

    scattering_anisotropy = .9
    scattering_coefficient = 10. #[m^-1]
    avg_free_path = 1./scattering_coefficient

    print("scattering_coefficient = "+str(scattering_coefficient))
    print("avg_free_path = "+str(avg_free_path))

    y = np.linspace(-1./8.,1./8., sample_size)
    x = -1. * np.ones_like(y)
    theta = np.zeros_like(y)

    #ci.mote_carlo()
    x_history, y_history = tls.mote_carlo(x,y,theta,n_steps,avg_free_path,sample_size,scattering_anisotropy,particles_left_inbox)

    #for knt, x in enumerate(x_history):
    #    print(x)

    x_history = np.array(x_history)
    y_history = np.array(y_history)

    np.savez(Path("mc_ss_2pw"+str(ss_exp)+".npz"),x_history=x_history,y_history=y_history)

    """print(x_history.shape)
    print(y_history.shape)

    n_grid_points = 129
    n_grid_cells = n_grid_points - 1
    delta_y = 2./(n_grid_cells)
    sections_list = [-1.+1e-8, -.75, -.5, -.25, 0.]
    tot_flux_sections = {}
    for sec in sections_list[:1]:
        f = ci.history_boundary_intersection(x_history,y_history,delta_y,n_grid_cells,sec)
        tot_flux_sections[sec] = f"""

    """fname = tls.get_mc_filename(scattering_anisotropy, scattering_coefficient, ss_exp, n_steps, n_grid_points)
    
    with open(Path("results",fname+".pkl"), "wb") as f:
        pickle.dump(tot_flux_sections, f)
    
    fig, ax = plt.subplots()

    y = np.linspace(-1.,1.,n_grid_points)
    y = .5*(y[:-1]+y[1:])

    for sec, flux in tot_flux_sections.items():

        ax.plot(y,flux,'-o',label='section at x = '+str(sec))

    ax.grid()
    ax.legend()
    plt.show()"""
    

    #np.savez(Path("results",fname),
    #         n_exits_per_cell_sec0=n_exits_per_cell_sec0,
    #         n_exits_per_cell_sec1=n_exits_per_cell_sec1,
    #         n_exits_per_cell_sec2=n_exits_per_cell_sec2,
    #         n_exits_per_cell_sec3=n_exits_per_cell_sec3,
    #         n_exits_per_cell_sec_m1=n_exits_per_cell_sec_m1)
    
    #fig, ax = plt.subplots()
    #rect = patches.Rectangle((-1, -1), 2, 2, linewidth=2, edgecolor='C2', facecolor='none')
    #ax.plot(x_history, y_history, '-oC0')
    #ax.set_aspect('equal', 'box')
    #ax.add_patch(rect)
    #ax.grid()
    #plt.show()

    #fig, ax = plt.subplots()
    #ax.bar(np.arange(n_grid_cells),n_exits_per_cell)
    #plt.show()

    #y = np.linspace(-1.,1.,n_grid_points)
    #fig, ax = plt.subplots()
    #ax.plot(.5*(y[:-1]+y[1:]),n_exits_per_cell_sec_m1,'-oC0',label='particles through cell')
    #ax.plot(.5*(y[:-1]+y[1:]),flux_sec_m1,'-xC1',label='flux through cell')
    #ax.grid()
    #ax.legend()
    #plt.show()




    