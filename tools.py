import numpy as np
from scipy.stats import expon

from pathlib import Path

import torchtt as tntt
import torch as tn


def get_pde_filename(g_,sc_,n_dofs_,n_dofs_rot_):
    g_string = '{:0.1f}'.format(g_).replace('.','p')
    sc_string = '{:0.1f}'.format(sc_).replace('.','p')
    return "sol_g"+g_string+"_sc"+sc_string+"_n"+str(n_dofs_)+"_nr"+str(n_dofs_rot_)+".npz"



def read_solution_tt(g_,sc_,n_dofs_,n_dofs_rot_):

    fname = get_pde_filename(g_,sc_,n_dofs_,n_dofs_rot_)

    data = np.load(Path("results",fname), allow_pickle=True)

    sol_cores = data["sol_cores"]

    sol_tt = tntt.TT([tn.Tensor(tn.tensor(sc, dtype=tn.float64)) for sc in sol_cores])

    return sol_tt, data['relative_residual']

def get_mc_filename(g, scattering_coefficient, ss_exp, n_steps, n_grid_points):
    g_string = '{:0.1f}'.format(g).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')
    
    return "sol_g"+g_string+"_sc"+sc_string+"_montecarlo"+"_sample_size_2pw"+str(ss_exp)+"_n_grid_points"+str(n_grid_points)

def scattering_inversion_hg(g,xi):
    return 2* np.arctan((1.-g)/(1.+g) * np.tan(np.pi*xi))

def mote_carlo(x,y,theta,n_steps,avg_free_path,sample_size,g,particles_left_inbox):

    x_history = [x.copy()]
    y_history = [y.copy()]

    in_box = np.ones_like(y,dtype=bool)
    print(in_box)

    for knt in range(n_steps):
        
        free_path = expon.rvs(scale=avg_free_path, size=sample_size)
        #plt.hist(free_path,bins=100,range=(0,5*avg_free_path))
        #plt.show()
                 
        xi = np.random.uniform(size=sample_size)
        if knt == 0:
            theta = np.zeros_like(y)
        else:
            theta_tilde = scattering_inversion_hg(g,xi)
            theta = theta + theta_tilde
        
        inside_ids = np.where(in_box)[0]
        outside_ids = np.where(np.logical_not(in_box))[0]

        x[inside_ids] = x[inside_ids] + free_path[inside_ids] * np.cos(theta[inside_ids])
        y[inside_ids] = y[inside_ids] + free_path[inside_ids] * np.sin(theta[inside_ids])
        x[outside_ids] = x[outside_ids]
        y[outside_ids] = y[outside_ids]

        #x = x + free_path * np.cos(theta)
        #y = y + free_path * np.sin(theta)

        x_history.append(x.copy())
        y_history.append(y.copy())

        c0_x = x > -1.
        c1_x = x < 1.

        c0_y = y > -1.
        c1_y = y < 1.

        x_in = np.logical_and(c0_x,c1_x)
        y_in = np.logical_and(c0_y,c1_y)
        in_box = np.logical_and(x_in,y_in)
        
        print("step# : "+str(knt)+" in_box/sample : "+str(np.sum(in_box)/sample_size))
        
        if np.sum(in_box)/sample_size < particles_left_inbox:
            break

    return x_history, y_history

    