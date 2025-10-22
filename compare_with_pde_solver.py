import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

import monte_carlo_tools.c_interface as ci

from scipy.stats import expon

from pathlib import Path

import tools as tls
import pickle

def read_pde_data():

    n_dofs_ = 129
    n_dofs_rot_ = 256

    theta = 2*np.pi * np.linspace(0,1,n_dofs_rot_,endpoint=False)

    g_string = '{:0.1f}'.format(g_scattering_coefficient).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')

    fname = "sol_g"+g_string+"_sc"+sc_string+"_n"+str(n_dofs_)+"_nr"+str(n_dofs_rot_)+".npz"

    print("reading: ", fname)

    data = np.load(Path("results",fname))

    x = np.linspace(-1.,1.,n_dofs_)
    y = np.linspace(-1.,1.,n_dofs_)

    u = data['u']
    relative_residual = data['relative_residual']

    return x, y, u, relative_residual, theta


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
    

    return data


if __name__ == "__main__":

    g_scattering_coefficient = .9
    scattering_coefficient = 5. #[m^-1]
    #

    #scale_factor = 1./2**19
    #scale_factor = 1./2**18
    scale_factor = 1./2**16

    flux_per_section = read_motecarlo()

    x, y_pde, u, relative_residual, theta = read_pde_data()

    delta_x = 2./(x.shape[0]-1)

    pde_sections = {}

    

    for sec in flux_per_section.keys():
        sec_id = int(sec//delta_x+(x.shape[0]-1)//2)
        pde_sections[sec] = np.sum(u,axis=0)[:,sec_id]
    
    y_mc = y_pde

    fig, ax = plt.subplots(1,5,figsize=(25,5))

    #fig, ax = plt.subplots(1,len(flux_per_section),figsize=(6*len(flux_per_section),6))
    _ = list(flux_per_section.keys())
    for knt, sec in enumerate(_):#enumerate([_[0],_[3]]):
        ax[knt].plot(y_pde,pde_sections[sec],'-oC0',label='PDE')
        ax[knt].plot(y_mc,flux_per_section[sec]*scale_factor,'-xC1',label='MC particles')
        ax[knt].grid()
        ax[knt].legend()
        ax[knt].set_title('Section at x = '+str(sec))
    

    g_string = '{:0.1f}'.format(g_scattering_coefficient).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')

    figname = "pde_vs_mc_scarreing_coeff"+sc_string+"_anisotropy"+g_string

    plt.savefig(Path("pics",figname+'.png'), bbox_inches='tight',dpi=300)
        
    plt.show()




    
    #sec0_id = np
    #sec1_id = np.where(x == -1./2.)[0][0]
    #sec2_id = np.where(x == -1./4.)[0][0]
    #sec3_id = np.where(x == 0.)[0][0]
    ##sec1_id = np.where(x == 1.)[0][0]
    
    
    #section_x0 = 
    #section_x1 = np.sum(u,axis=0)[:,sec1_id]
    #section_x2 = np.sum(u,axis=0)[:,sec2_id]
    #section_x3 = np.sum(u,axis=0)[:,sec3_id]
    #section_xm1 = np.sum(u,axis=0)[:,0]

    #fig, ax = plt.subplots()
    ##ax.imshow(section_x0)
    ##ax.imshow(theta_)
    ##ax.imshow(esse_dot_enne)
    ##ax.plot(y_pde,flux_x0,'-oC0',label='PDE flux at x=0')
    #sec_id = 0
    ##ax.plot(y_pde,section_x_m1[sec_id,:])
    ##ax.plot(y_pde,esse_dot_enne[sec_id,:])
    #ax.plot(y_pde,flux_x_m1)
    ##ax.plot(y_pde,section_x0[2,:])
    #ax.grid()
    #plt.show()

    

    """y_mc, n_exits_per_cell_sec0, n_exits_per_cell_sec1, n_exits_per_cell_sec2, n_exits_per_cell_sec3, n_exits_per_cell_sec_m1 = read_motecarlo()

    y_mc = .5*(y_mc[:-1]+y_mc[1:])
    
    
    #fig,ax = plt.subplots(1,2)
    ##ax[0].plot(y_pde,section_xm1,'-oC0',label='PDE')
    #ax[1].plot(y_mc,n_exits_per_cell_sec_m1,'-xC1',label='Monte Carlo')
    ##ax.grid()
    ##ax.legend()
    #plt.show()
    

    fig, ax = plt.subplots(1,3,figsize=(18,6))

    ax[0].plot(y_pde,section_xm1,'-oC0',label='PDE')
    ax[0].plot(y_mc,n_exits_per_cell_sec_m1*scale_factor,'-xC1',label='MC particles')
    #ax[0].plot(y_mc,flux_sec_m1*scale_factor,'-xC2',label='MC flux')
    ax[0].grid()
    ax[0].legend()
    ax[0].set_title('Midsection')

    ax[1].plot(y_pde,section_x0,'-oC0',label='PDE')
    ax[1].plot(y_mc,n_exits_per_cell_sec0*scale_factor,'-xC1',label='Monte Carlo')
    #ax[1].plot(y_mc,flux_sec0*scale_factor,'-xC2',label='MC flux')
    ax[1].grid()
    ax[1].legend()
    #ax[1].set_title('Midsection')
    #ax[0].set_yscale('log')
    

    
    ax[2].plot(y_pde,section_x1,'-oC0',label='PDE')
    ax[2].plot(y_mc,n_exits_per_cell_sec1*scale_factor,'-xC1',label='MC particles')
    #ax[2].plot(y_mc,flux_sec1*scale_factor,'-xC2',label='MC flux')
    ax[2].grid()
    ax[2].legend()
    #ax[2].set_title('Outlet')
    #ax[1].set_yscale('log')

    plt.show()"""

    




    