import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

import monte_carlo_tools.c_interface as ci

from scipy.stats import expon

from pathlib import Path

def read_pde_data():

    n_dofs_ = 129
    n_dofs_rot_ = 128

    g_string = '{:0.1f}'.format(g_scattering_coefficient).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')

    fname = "sol_g"+g_string+"_sc"+sc_string+"_n"+str(n_dofs_)+"_nr"+str(n_dofs_rot_)+".npz"

    print("reading: ", fname)

    data = np.load(Path(fname))

    x = np.linspace(-1.,1.,n_dofs_)
    y = np.linspace(-1.,1.,n_dofs_)

    u = data['u']
    relative_residual = data['relative_residual']

    return x, y, u, relative_residual


def normalize_data(data):
    n_dofs = data.shape[0]
    ids = [n_dofs//2 - 2,n_dofs//2 - 1, n_dofs//2, n_dofs//2 + 1, n_dofs//2 + 2]

    u_max = np.amax(data[ids])
    u_min = data[-1]

    return (data - u_min)/(u_max - u_min)



def read_motecarlo():

    n_dofs_ = 129

    g_string = '{:0.1f}'.format(g_scattering_coefficient).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')

    fname = "sol_g"+g_string+"_sc"+sc_string+"_montecarlo"+"_n_grid_points"+str(n_dofs_)+".npz"

    print("reading: ", fname)

    data = np.load(Path(fname))

    n_exits_per_cell_sec_m1 = data['n_exits_per_cell_sec_m1']

    n_exits_per_cell_sec0 = data['n_exits_per_cell_sec0']
    n_exits_per_cell_sec1 = data['n_exits_per_cell_sec1']

    y = np.linspace(-1.,1.,n_dofs_)

    return y, n_exits_per_cell_sec0, n_exits_per_cell_sec1, n_exits_per_cell_sec_m1


if __name__ == "__main__":

    g_scattering_coefficient = .9
    scattering_coefficient = 10. #[m^-1]


    x, y_pde, u, relative_residual = read_pde_data()

    #scale_factor = 1./2**19
    scale_factor = 1./2**16

    sec0_id = np.where(x == 0.)[0][0]
    sec1_id = np.where(x == 1.)[0][0]
    print(sec0_id)
    print(sec1_id)

    section_x0 = np.sum(u,axis=0)[:,sec0_id]
    section_x1 = np.sum(u,axis=0)[:,sec1_id]

    y_mc, n_exits_per_cell_sec0, n_exits_per_cell_sec1, n_exits_per_cell_sec_m1 = read_motecarlo()

    y_mc = .5*(y_mc[:-1]+y_mc[1:])
    
    
    fig,ax = plt.subplots(1,2)

    section_xm1 = np.reshape(u[0,:,0],u.shape[2:])#np.sum(u,axis=0)[:,0]
    

    ax[0].plot(y_pde,section_xm1,'-oC0',label='PDE')
    ax[1].plot(y_mc,n_exits_per_cell_sec_m1,'-xC1',label='Monte Carlo')

    #ax.grid()
    #ax.legend()

    plt.show()
    

    fig, ax = plt.subplots(1,3,figsize=(18,6))

    ax[0].plot(y_pde,section_xm1,'-oC0',label='PDE')
    ax[0].plot(y_mc,n_exits_per_cell_sec_m1*scale_factor,'-xC1',label='Monte Carlo')
    ax[0].grid()
    ax[0].legend()
    ax[0].set_title('Midsection')

    ax[1].plot(y_pde,section_x0,'-oC0',label='PDE')
    ax[1].plot(y_mc,n_exits_per_cell_sec0*scale_factor,'-xC1',label='Monte Carlo')
    ax[1].grid()
    ax[1].legend()
    ax[1].set_title('Midsection')
    #ax[0].set_yscale('log')
    

    
    ax[2].plot(y_pde,section_x1,'-oC0',label='PDE')
    ax[2].plot(y_mc,n_exits_per_cell_sec1*scale_factor,'-xC1',label='Monte Carlo')
    ax[2].grid()
    ax[2].legend()
    ax[2].set_title('Outlet')
    #ax[1].set_yscale('log')

    plt.show()

    




    