import ctypes
import numpy as np
import numpy.ctypeslib as npct

from monte_carlo_tools.c_code.install_path import c_interface_path
from monte_carlo_tools.c_code.install_path import lib_name

import time

import os


lib_file = os.path.join(c_interface_path, lib_name)

aux = os.path.abspath(lib_file)

_lib_ = ctypes.CDLL(aux)

array_1d_double = npct.ndpointer(dtype=np.double, ndim=1,
        flags='CONTIGUOUS')
array_1d_int = npct.ndpointer(dtype=np.int32, ndim=1,
        flags='CONTIGUOUS')

array_1d_int64 = npct.ndpointer(dtype=np.int64, ndim=1,
        flags='CONTIGUOUS')

pointer_int = ctypes.POINTER(ctypes.c_int)
pointer_double = ctypes.POINTER(ctypes.c_double)

_lib_.c_cos.restype = None
_lib_.c_cos.argtypes = [ctypes.c_int,array_1d_double,array_1d_double]


def cos(x):

    x_ = x.flatten().astype(np.float64)
    n_ = np.int32(len(x))
    y_ = np.float64(np.zeros_like(x_))

    _lib_.c_cos(n_,x_,y_)

    y = np.reshape(y_,x.shape)

    return 

_lib_.c_monte_carlo.restype = None
_lib_.c_monte_carlo.argtypes = None
#_lib_.c_monte_carlo.argtypes = [array_1d_double,array_1d_double,array_1d_double,#x,y,theta,
#                                ctypes.c_int,ctypes.c_double,#n_steps,avg_free_path,
#                                ctypes.c_int,ctypes.c_double,#sample_size,g,particles_left_inbox
#                                ctypes.c_int,#n_grid_cells
#                                ctypes.c_double,ctypes.c_double,ctypes.c_double,# x_sec0,x_sec1,x_sec2
#                                array_1d_double,array_1d_double,array_1d_double]# flux_sec0,flux_sec1,flux_sec2

                                

#def mote_carlo(x,y,theta,
#               n_steps,avg_free_path,
#               sample_size,g,particles_left_inbox,
#               n_grid_cells,
#               x_sec0,x_sec1,x_sec2,
#               flux_sec0,flux_sec1,flux_sec2):
def mote_carlo():
    
    print("stocazzo")
    _lib_.c_monte_carlo()
    return None
    

"""def history_boundary_intersection(x_history,y_history,delta_y,n_grid_cells,x_section):

    start = time.time()

    x_history_ = x_history.flatten().astype(np.float64)
    y_history_ = y_history.flatten().astype(np.float64)

    n_steps = np.int32(x_history.shape[0])
    n_particles = np.int32(x_history.shape[1])
    delta_y_ = np.float64(delta_y)
    n_grid_cells_ = np.int32(n_grid_cells)

    n_exits_per_cell = np.zeros((n_grid_cells),dtype=np.int32)

    _lib_.c_history_boundary_intersection(n_steps,n_particles,
                                          x_history_,y_history_,
                                          delta_y_,n_grid_cells_,
                                          x_section,
                                           n_exits_per_cell)
    
    end = time.time()

    print(f"history, grid intersection time: {end - start:.4f} seconds")

    return n_exits_per_cell"""



_lib_.c_history_circle_intersection.restype = None
_lib_.c_history_circle_intersection.argtypes = [ctypes.c_int, ctypes.c_int,
                                               array_1d_double,array_1d_double,
                                               ctypes.c_double,ctypes.c_int,
                                               ctypes.c_double,
                                               array_1d_int]

def history_circle_intersection(x_history,y_history,delta_y,n_grid_cells,x_section):
    start = time.time()

    #print(x_history.shape)
    #print(y_history.shape)

    
    x_history_ = x_history.ravel()#.flatten()#.astype(np.float64)
    y_history_ = y_history.ravel()#.flatten()#.astype(np.float64)

    #print(x_history_.shape)
    #print(y_history_.shape)
    
    n_steps = np.int32(x_history.shape[0])
    n_particles = np.int32(x_history.shape[1])
    delta_y_ = np.float64(delta_y)
    n_grid_cells_ = np.int32(n_grid_cells)
    
    n_exits_per_cell = np.zeros((n_grid_cells),dtype=np.int32)

    _lib_.c_history_circle_intersection(n_steps,n_particles,
                                          x_history_,y_history_,
                                          delta_y_,n_grid_cells_,
                                          x_section,
                                          n_exits_per_cell)

    end = time.time()

    print(f"python timing: {end - start:.6f} seconds")

    return None


_lib_.c_history_circle_intersection_parallel.restype = None
_lib_.c_history_circle_intersection_parallel.argtypes = [ctypes.c_int, ctypes.c_int,
                                               array_1d_double,array_1d_double,
                                               ctypes.c_double,ctypes.c_int,
                                               ctypes.c_double,
                                               array_1d_int]


def history_circle_intersection_parallel(x_history,y_history,delta_y,n_grid_cells,x_section):
    start = time.time()

    #print(x_history.shape)
    #print(y_history.shape)

    
    x_history_ = x_history.ravel()#.flatten()#.astype(np.float64)
    y_history_ = y_history.ravel()#.flatten()#.astype(np.float64)

    #print(x_history_.shape)
    #print(y_history_.shape)
    
    n_steps = np.int32(x_history.shape[0])
    n_particles = np.int32(x_history.shape[1])
    delta_y_ = np.float64(delta_y)
    n_grid_cells_ = np.int32(n_grid_cells)
    
    n_exits_per_cell = np.zeros((n_grid_cells),dtype=np.int32)

    _lib_.c_history_circle_intersection_parallel(n_steps,n_particles,
                                          x_history_,y_history_,
                                          delta_y_,n_grid_cells_,
                                          x_section,
                                          n_exits_per_cell)

    end = time.time()

    print(f"parallel python timing: {end - start:.6f} seconds")

    return None



_lib_.c_history_boundary_intersection.restype = None
_lib_.c_history_boundary_intersection.argtypes = [ctypes.c_int, ctypes.c_int,
                                               array_1d_double,array_1d_double,
                                               ctypes.c_double,ctypes.c_int,
                                               ctypes.c_double,
                                               array_1d_int]

def history_boundary_intersection(x_history,y_history,delta_y,n_grid_cells,x_section):

    start = time.time()

    x_history_ = x_history.flatten()#.astype(np.float64)
    y_history_ = y_history.flatten()#.astype(np.float64)

    n_steps = np.int32(x_history.shape[0])
    n_particles = np.int32(x_history.shape[1])
    delta_y_ = np.float64(delta_y)
    n_grid_cells_ = np.int32(n_grid_cells)

    n_exits_per_cell = np.zeros((n_grid_cells),dtype=np.int32)

    s0 = time.time()
    print(f">>>> {s0 - start:.4f} seconds")


    _lib_.c_history_boundary_intersection(n_steps,n_particles,
                                          x_history_,y_history_,
                                          delta_y_,n_grid_cells_,
                                          x_section,
                                          n_exits_per_cell)
    
    end = time.time()
    print(f"history, grid intersection time: {end - start:.4f} seconds")

    return n_exits_per_cell

_lib_.c_evaluate_flux.restype = None
_lib_.c_evaluate_flux.argtypes = [ctypes.c_int, ctypes.c_int,
                                               array_1d_double,array_1d_double,
                                               ctypes.c_double,ctypes.c_int,
                                               ctypes.c_double,
                                               array_1d_double]

def history_boundary_flux(x_history,y_history,delta_y,n_grid_cells,x_section):

    x_history_ = x_history.flatten().astype(np.float64)
    y_history_ = y_history.flatten().astype(np.float64)

    n_steps = np.int32(x_history.shape[0])
    n_particles = np.int32(x_history.shape[1])
    delta_y_ = np.float64(delta_y)
    n_grid_cells_ = np.int32(n_grid_cells)

    flux_per_cell = np.zeros((n_grid_cells),dtype=np.float64)

    _lib_.c_evaluate_flux(n_steps,n_particles,
                                          x_history_,y_history_,
                                          delta_y_,n_grid_cells_,
                                          x_section,
                                        flux_per_cell)
    
    #print(n_exits_per_cell)

    return flux_per_cell

    

"""_lib_.c_unique_list.restype = None
_lib_.c_unique_list.argtypes = None

def unique_list():

    _lib_.c_unique_list()

_lib_.c_ghost_segment_intersection.restype = None
_lib_.c_ghost_segment_intersection.argtypes = [ctypes.c_double,ctypes.c_double,ctypes.c_double,
                                               ctypes.c_double,ctypes.c_double,ctypes.c_double,
                                               array_1d_double,ctypes.c_int,ctypes.c_int,
                                               array_1d_int,array_1d_double]

def ghost_segment_intersection(ghost,segments,max_intersections=30000):

    assert segments.shape[1] == 6

    segments_ = np.float64(segments.flatten())
    segments_rows = np.int32(segments.shape[0])
    segments_cols = np.int32(segments.shape[1])

    max_intersections*=segments_rows

    n_intersections_per_segment = np.zeros((segments.shape[0]),dtype=np.int32)
    intersections_buffer = np.zeros((max_intersections),dtype=np.float64)

    _lib_.c_ghost_segment_intersection(ghost.length_x,ghost.length_y,ghost.length_z,
                                       ghost.delta_x,ghost.delta_y,ghost.delta_z,
                                       segments_,segments_rows,segments_cols,
                                       n_intersections_per_segment,
                                       intersections_buffer)

    assert np.sum(n_intersections_per_segment) < max_intersections

    kont = 0
    intersections = []
    for i in range(segments_rows):
        end = kont+3*n_intersections_per_segment[i]
        intersections.append(np.reshape(intersections_buffer[kont:end],(-1,3)))
        kont+=3*n_intersections_per_segment[i]

    return intersections


_lib_.c_point_in_detector_view_field.restype = None
_lib_.c_point_in_detector_view_field.argtypes = [array_1d_double,
                                                 ctypes.c_int,array_1d_double,array_1d_int]


def point_in_detector_view_field(dfv,points):

    dfv_cell = dfv.cell.flatten()

    n_points = np.int32(points.shape[0])
    points_ = np.float64(points.flatten())
    is_inside_ = np.zeros(n_points,dtype=np.int32)

    _lib_.c_point_in_detector_view_field(dfv_cell,n_points,points_,is_inside_)

    return is_inside_==1

_lib_.c_point_in_detector_view_pyramid.restype = None
_lib_.c_point_in_detector_view_pyramid.argtypes = [array_1d_double,
                                                 ctypes.c_int,array_1d_double,array_1d_int]

def point_in_detector_view_pyramid(dfv,points):

    dfv_cell = dfv.cell.flatten()

    n_points = np.int32(points.shape[0])
    points_ = np.float64(points.flatten())
    is_inside_ = np.zeros(n_points,dtype=np.int32)

    _lib_.c_point_in_detector_view_pyramid(dfv_cell,n_points,points_,is_inside_)

    return is_inside_==1




_lib_.c_integrate_attenuation_map.restype = None
_lib_.c_integrate_attenuation_map.argtypes = [ctypes.c_double,ctypes.c_double,ctypes.c_double,
                                              ctypes.c_double,ctypes.c_double,ctypes.c_double,
                                               array_1d_double,ctypes.c_int,ctypes.c_int,
                                               array_1d_double,ctypes.c_int,ctypes.c_int,
                                               array_1d_double]


def integrate_attenuation_map(ghost,att_map,segments):

    assert segments.shape[1] == 6

    map_ = np.float64(att_map.flatten())
    map_rows = np.int32(att_map.shape[0])
    map_cols = np.int32(att_map.shape[1])


    segments_ = np.float64(segments.flatten())
    segments_rows = np.int32(segments.shape[0])
    segments_cols = np.int32(segments.shape[1])

    integrals = np.zeros(segments.shape[0],dtype=np.float64)


    _lib_.c_integrate_attenuation_map(ghost.length_x,ghost.length_y,ghost.length_z,
                                       ghost.delta_x,ghost.delta_y,ghost.delta_z,
                                       map_,map_rows,map_cols,
                                       segments_,segments_rows,segments_cols,
                                       integrals)
    return integrals


_lib_.c_solid_angle.restype = None
_lib_.c_solid_angle.argtypes = [ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_double,
                                ctypes.c_int,array_1d_double,array_1d_double,
                                ctypes.c_int,array_1d_double,array_1d_double,array_1d_double,array_1d_double]


def solid_angle(x0,x,y,z,solid_angle_xy,detectors_array,ghost,collimators_array):

    ny = np.int32(y.shape[0])
    y_ = np.float64(y.flatten())
    x_ = np.float64(x.flatten())
    nz = np.int32(z.shape[0])
    z_ = np.float64(z.flatten())

    solid_angle_xy_ = np.float64(np.array(solid_angle_xy))
    spatial_response = np.zeros((ny),dtype=np.float64)
    correction_factor = np.zeros((ny),dtype=np.float64)

    det_z = np.float64(detectors_array.length_z)
    g_ly = np.float64(ghost.length_y)
    g_lz = np.float64(ghost.length_z)
    c_ly = np.float64(collimators_array.length_y)

    _lib_.c_solid_angle(x0, det_z, g_ly, g_lz, c_ly,
                        ny,x_,y_,nz,z_,solid_angle_xy_,
                        spatial_response,correction_factor)

    return spatial_response, correction_factor"""
