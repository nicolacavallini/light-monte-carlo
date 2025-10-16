import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches

import monte_carlo_tools.c_interface as ci

from pathlib import Path

from scipy.stats import expon

if __name__ == "__main__":
    
    sample_size = 2**20
    #sample_size = 2**23

    g = .9
    scattering_coefficient = 10. #[m^-1]
    avg_free_path = 1./scattering_coefficient

    print("scattering_coefficient = "+str(scattering_coefficient))
    print("avg_free_path = "+str(avg_free_path))

    y = np.linspace(-1./8.,1./8., sample_size)
    x = -1. * np.ones_like(y)
    theta = np.zeros_like(y)

    x_history = [x.copy()]
    y_history = [y.copy()]

    n_steps = 160

    for knt in range(n_steps):
        
        free_path = expon.rvs(scale=avg_free_path, size=sample_size)
        #plt.hist(free_path,bins=100,range=(0,5*avg_free_path))
        #plt.show()
                 
        xi = np.random.uniform(size=sample_size)
        if knt == 0:
            theta = np.zeros_like(y)
        else:
            theta_tilde = 2* np.arctan((1.-g)/(1.+g) * np.tan(np.pi*xi))
            theta = theta + theta_tilde
        x = x + free_path * np.cos(theta)
        y = y + free_path * np.sin(theta)

        x_history.append(x.copy())
        y_history.append(y.copy())

        c0_x = x > -1.
        c1_x = x < 1.

        c0_y = y > -1.
        c1_y = y < 1.

        x_in = np.logical_and(c0_x,c1_x)
        y_in = np.logical_and(c0_y,c1_y)
        in_box = np.logical_and(x_in,y_in)
        print("step# : "+str(knt))
        print("in_box/sample : "+str(np.sum(in_box)/sample_size))
        
        if np.sum(in_box) == 0:
            break

        
    
    #for knt, x in enumerate(x_history):
    #    print(x)

    x_history = np.array(x_history)
    y_history = np.array(y_history)

    print(x_history.shape)
    print(y_history.shape)

    #row_id, col_id = np.where(x_history > 1.)
    #print(row_id)
    #print(col_id)

    n_grid_points = 129
    n_grid_cells = n_grid_points - 1
    delta_y = 2./(n_grid_cells)
    n_exits_per_cell_sec_m1 = ci.history_boundary_intersection(x_history,y_history,delta_y,n_grid_cells,-1.+1e-8)
    n_exits_per_cell_sec0 = ci.history_boundary_intersection(x_history,y_history,delta_y,n_grid_cells,0.)
    n_exits_per_cell_sec1 = ci.history_boundary_intersection(x_history,y_history,delta_y,n_grid_cells,1.)


    g_string = '{:0.1f}'.format(g).replace('.','p')
    sc_string = '{:0.1f}'.format(scattering_coefficient).replace('.','p')
    fname = "sol_g"+g_string+"_sc"+sc_string+"_montecarlo"+"_n_grid_points"+str(n_grid_points)+".npz"
    np.savez(Path(fname),n_exits_per_cell_sec0=n_exits_per_cell_sec0,n_exits_per_cell_sec1=n_exits_per_cell_sec1,
             n_exits_per_cell_sec_m1=n_exits_per_cell_sec_m1)
    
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

    y = np.linspace(-1.,1.,n_grid_points)
    fig, ax = plt.subplots()
    ax.plot(.5*(y[:-1]+y[1:]),n_exits_per_cell_sec_m1,'-oC0',label='inlet')
    ax.plot(.5*(y[:-1]+y[1:]),n_exits_per_cell_sec0,'-oC1',label='midsection')
    ax.plot(.5*(y[:-1]+y[1:]),n_exits_per_cell_sec1,'-oC2',label='outlet')
    ax.grid()
    ax.legend()
    plt.show()




    