import numpy as np
import matplotlib.pyplot as plt

import matplotlib.patches as patches

import monte_carlo_tools.c_interface as ci

def test_cosine():

    x = np.linspace(0,1,7)

    y = ci.cos(x)

    ck = np.cos(x)

    assert np.allclose(y,ck)

def test_history_process_00():

    x_history = np.array([[.6,.65,.55,.9],[.8,.85,.75,1.05],[1.05,1.1,1.05,.95]])
    y_history = np.array([[.01,.1,.55,-.1],[.1,.5,.7,-.2],[.05,.2,.7,-.3]])

    print(x_history.shape)
    print(y_history.shape)

    n_grid_points = 5

    n_grid_cells = n_grid_points - 1

    delta_y = 2./(n_grid_cells)

    n_exits_per_cell = ci.history_boundary_intersection(x_history,y_history,delta_y,n_grid_cells,1.)

    print(n_exits_per_cell)

    rect = patches.Rectangle((-1, -1), 2, 2, linewidth=2, edgecolor='C2', facecolor='none')
    
    #plt.hist(theta1,bins=10)
    #plt.show()

    fig, ax = plt.subplots()

    ax.plot(x_history, y_history, '-oC0')
    
    ax.set_aspect('equal', 'box')
    ax.add_patch(rect)
    ax.grid()
    ax.set_xticks([-1,-.5,0,.5,1])
    ax.set_yticks([-1,-.5,0,.5,1])

    plt.show()

def test_history_process_01():

    length = .5

    x0 = .8

    x_history = np.array([[x0,x0,x0,x0],
                      [x0+length*np.sqrt(3)/2,
                       x0+length/np.sqrt(2.),
                       x0+length*1./2,
                       x0+length*np.sqrt(3)/2]])
    
    y0 = [.5,0.,-.5,-1]
    
    y_history = np.array([y0,
                      [y0[0]+length*1./2.,
                       y0[1]+length/np.sqrt(2.),
                       y0[2]+length*np.sqrt(3)/2.,
                       y0[3]+length*1./2.]])
    
    n_grid_points = 5

    n_grid_cells = n_grid_points - 1

    delta_y = 2./(n_grid_cells)

    flux_per_cell = ci.history_boundary_flux(x_history,y_history,delta_y,n_grid_cells,1.)

    expected = np.cos(np.array([np.pi/6, np.pi/3, np.pi/4, np.pi/6]))

    assert np.allclose(flux_per_cell,expected), "Flux does not match expected"
    
    #x_history = np.array([[]])
    #y_history = np.array([[0,.3]])
    
    #plt.hist(theta1,bins=10)
    #plt.show()

    fig, ax = plt.subplots()

    rect = patches.Rectangle((-1, -1), 2, 2, linewidth=2, edgecolor='C2', facecolor='none')

    ax.plot(x_history, y_history, '-oC0')
    
    ax.set_aspect('equal', 'box')
    ax.add_patch(rect)
    ax.grid()
    ax.set_xticks([-1,-.5,0,.5,1])
    ax.set_yticks([-1,-.5,0,.5,1])

    plt.show()


def test_history_process_02():

    length = .5

    x0 = .8

    x_history = np.array([[x0,x0,x0,x0,x0,x0,x0,x0],
                      [x0+length*np.sqrt(3)/2,
                       x0+length/np.sqrt(2.),
                       x0+length*1./2,
                       x0+length*np.sqrt(3)/2,
                       x0+length*np.sqrt(3)/2,
                       x0+length/np.sqrt(2.),
                       x0+length*1./2,
                       x0+length*np.sqrt(3)/2]])
    
    y0 = [.5,0.,-.5,-1,1,.5,0.,-.5]
    
    y_history = np.array([y0,
                      [y0[0]+length*1./2.,
                       y0[1]+length/np.sqrt(2.),
                       y0[2]+length*np.sqrt(3)/2.,
                       y0[3]+length*1./2.,
                       y0[4]-length*1./2.,
                       y0[5]-length/np.sqrt(2.),
                       y0[6]-length*np.sqrt(3)/2.,
                       y0[7]-length*1./2.]])
    
    n_grid_points = 5

    n_grid_cells = n_grid_points - 1

    delta_y = 2./(n_grid_cells)

    
    flux_per_cell = ci.history_boundary_flux(x_history,y_history,delta_y,n_grid_cells,1.)

    expected = 2.*np.cos(np.array([np.pi/6, np.pi/3, np.pi/4, np.pi/6]))

    assert np.allclose(flux_per_cell,expected), "Flux does not match expected"
    
    fig, ax = plt.subplots()

    rect = patches.Rectangle((-1, -1), 2, 2, linewidth=2, edgecolor='C2', facecolor='none')

    ax.plot(x_history, y_history, '-oC0')
    
    ax.set_aspect('equal', 'box')
    ax.add_patch(rect)
    ax.grid()
    ax.set_xticks([-1,-.5,0,.5,1])
    ax.set_yticks([-1,-.5,0,.5,1])

    plt.show()


def test_history_circles_00():

    data = np.load("hisotories_3x4.npz")
    x_history = data['x_history']
    y_history = data['y_history']

    n_grid_cells = 2**7

    delta_y = 2./(n_grid_cells)

    x_section = 0.

    ci.history_circle_intersection(x_history,y_history,delta_y,n_grid_cells,x_section)


def test_history_circles_01():

    
    x_history = np.array([[0,0,0,0,0,0],[1,1,1,1,1,1]],dtype=np.float64)

    y_history = np.array([[.8,.85,.1,.15,-.1,.15],[.8,.85,.1,.15,-.1,.15]],dtype=np.float64)

    n_dofs = 2**2+1

    delta_y = 2./(n_dofs)

    x_section = 0.5


    flux_per_circle = ci.segment_hit_circle(x_history,y_history,delta_y,n_dofs,x_section)

    print(flux_per_circle)


#def test_history_circles_01():
#
#    data = np.load("mc_ss_2pw22.npz")
#    x_history = data['x_history']
#    y_history = data['y_history']
#
#    n_grid_cells = 2**7
#
#    delta_y = 2./(n_grid_cells)
#
#    x_section = 0.
#
#
#    ci.segment_hit_circle(x_history,y_history,delta_y,n_grid_cells,x_section)

    




if __name__ == "__main__":

    #test_cosine()

    #test_history_process_00()

    #test_history_process_02()

    #test_history_circles_00()
    test_history_circles_01()
    

    

    

    