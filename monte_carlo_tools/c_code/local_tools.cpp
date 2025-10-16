#include "local_tools.h"
#include <list>

#include <iostream>

#include <cmath>

#include <chrono>


extern "C" void c_cos(int n_, double * x_p, double * y_p)
{
    Vector x(Eigen::Map<Vector>(x_p,n_));
    Vector y(Eigen::Map<Vector>(y_p,n_));

    y = Eigen::cos(x.array());

    Eigen::Map<Vector>( y_p, n_) =   y;
}

extern "C" void c_history_boundary_intersection(int n_steps, 
                                                int n_particles, double * x_h_p, double * y_h_p,
                                                double delta_y, int n_grid_cells, double x_section, int * n_exits_per_cell_p)
{

  Matrix x_histories(Eigen::Map<Matrix>(x_h_p,n_particles,n_steps).transpose());
  Matrix y_histories(Eigen::Map<Matrix>(y_h_p,n_particles,n_steps).transpose());

  std::cout << "n_particles = " << n_particles << std::endl;// cols
  std::cout << "n_steps = " << n_steps << std::endl;// rows

  //std::cout << x_histories << std::endl;

  Vector_int n_exits_per_cell(Eigen::Map<Vector_int>(n_exits_per_cell_p,n_grid_cells));

  //std::cout << n_exits_per_cell << std::endl;
  
  double y_boundary = -1.;

  for (int p = 0; p < n_particles; p++)
  {
    for (int s = 1; s<n_steps; s++)
    {
      double x0 = x_histories(s-1,p);
      double y0 = y_histories(s-1,p);
      double x1 = x_histories(s,p);
      double y1 = y_histories(s,p);

      if (x1 > x_section && x0 <= x_section)
      {
        double t = (x_section-x0)/(x1-x0);
        double y = y0 + t*(y1-y0);
        
        int cell_id = std::floor((y-y_boundary)/delta_y);
        
        //std::cout << "particle " << p << " step " << s << " exit at (1," << y << ")" << ", cell_id = " << cell_id<< std::endl;
        if (cell_id > 0 && cell_id < n_grid_cells)
          n_exits_per_cell(cell_id)++;
        
      }
    }

    Eigen::Map<Vector_int>( n_exits_per_cell_p, n_grid_cells) =   n_exits_per_cell;

  }




    //Vector x(Eigen::Map<Vector>(x_p,n_));
    //Vector y(Eigen::Map<Vector>(y_p,n_));
    //y = Eigen::cos(x.array());
    //Eigen::Map<Vector>( y_p, n_) =   y;
}


extern "C" void c_evaluate_flux(int n_steps, 
                                int n_particles, double * x_h_p, double * y_h_p,
                                double delta_y, int n_grid_cells, double x_section, double * flux_per_cell_p)
{

  double nx = 1.;
  double ny = 0.;

  Matrix x_histories(Eigen::Map<Matrix>(x_h_p,n_particles,n_steps).transpose());
  Matrix y_histories(Eigen::Map<Matrix>(y_h_p,n_particles,n_steps).transpose());

  std::cout << "n_particles = " << n_particles << std::endl;// cols
  std::cout << "n_steps = " << n_steps << std::endl;// rows

  //std::cout << x_histories << std::endl;

  Vector flux_per_cell(Eigen::Map<Vector>(flux_per_cell_p,n_grid_cells));

  //std::cout << n_exits_per_cell << std::endl;
  
  double y_boundary = -1.;

  for (int p = 0; p < n_particles; p++)
  {
    for (int s = 1; s<n_steps; s++)
    {
      std::cout << "=====" << std::endl;
      double x0 = x_histories(s-1,p);
      double y0 = y_histories(s-1,p);
      double x1 = x_histories(s,p);
      double y1 = y_histories(s,p);

      
      if (x1 > x_section && x0 <= x_section)
      {
        double length_segment = std::sqrt( (x1-x0)*(x1-x0) + (y1-y0)*(y1-y0) );
        double flux = ((x1-x0)*nx+(y1-y0)*ny)/(length_segment);
        std::cout << "particle " << p << " step " << s << " segment length = " << length_segment << " flux = " << flux << std::endl;
        double t = (x_section-x0)/(x1-x0);
        double y = y0 + t*(y1-y0);
        
        int cell_id = std::floor((y-y_boundary)/delta_y);
        
        
        std::cout << "particle " << p << " step " << s << " exit at (1," << y << ")" << ", cell_id = " << cell_id<< std::endl;
        if (cell_id >= 0 && cell_id < n_grid_cells)
            flux_per_cell(cell_id) += flux;
          
        
      }
      std::cout << "=====" << std::endl;
    }

    Eigen::Map<Vector>( flux_per_cell_p, n_grid_cells) = flux_per_cell;

  }




    //Vector x(Eigen::Map<Vector>(x_p,n_));
    //Vector y(Eigen::Map<Vector>(y_p,n_));
    //y = Eigen::cos(x.array());
    //Eigen::Map<Vector>( y_p, n_) =   y;
}

/*struct less_than_key
{
    inline bool operator() (const Point &i, const Point &o)
    {
      if (i(0) != o(0)) {
          return i(0) < o(0);
      }
      if (i(1) != o(1)) {
          return i(1)< o(1);
      }
      return i(2) < o(2);
    }
};



extern "C" void c_unique_list()
{


    std::cout << "integral test" <<std::endl;

    double integral=0;

    auto start = std::chrono::steady_clock::now();

    for (int i = 0; i < 600; i++)
    {
      for (int j = 0; j < 600; j++)
      {
        for (int k = 0; k < 600; k++)
        {
          for (int l = 0; l < 100; l++)
          {
            integral+=5.*i+.3*j+.3*k;
          }
        }
      }
    }

    std::chrono::duration<double> elapsed_seconds = std::chrono::steady_clock::now()-start;
    std::cout << "integral test assemble time: " << elapsed_seconds.count() << "s\n";

    //y = Eigen::cos(x.array());

    //Eigen::Map<Vector>( y_p, n_) =   y;
}

//void

void swap_coords(const int d, const Point & p0, const Point &p1, double & c0, double & c1)
{

  if (p0(d) < p1(d)){
    c0 = p0(d);
    c1 = p1(d);
  } else
  {
    c0 = p1(d);
    c1 = p0(d);
  }

}

std::vector<Point> ghost_segment_intersection(const Point & p0, const Point &p1, const Ghost & ghost)
{
  std::vector<Point> intersections(0);
  std::vector<double> parametric_coord(0);

  for (int d = 0 ; d < dim; d++)
  {
    double c0, c1;
    swap_coords(d,p0,p1,c0,c1);

    double coord_length = p1(d)-p0(d);


    for (int i =0 ; i < ghost.n[d]+1; i++)
    {
      double c = ghost.origin[d] + i * ghost.delta[d];

      if (c > c0 && c < c1)
      {
        double t = (c - p0(d))/coord_length;

        Point local_intersection;
        for (int l =0; l < dim; l++){
          local_intersection(l) = p0(l)+t*(p1(l)-p0(l));
        }
        intersections.push_back(local_intersection);
        parametric_coord.push_back(t);
      }
    }
  }

  intersections.push_back(p0);
  parametric_coord.push_back(0.);
  intersections.push_back(p1);
  parametric_coord.push_back(1.);

  std::vector<Point> t_sorted_intersections(intersections.size());
  std::vector<std::size_t> ids = sort_indexes(parametric_coord);

  for (std::size_t i =0; i < t_sorted_intersections.size(); i++)
  {
    t_sorted_intersections[i] = intersections[ids[i]];
  }

  return t_sorted_intersections;
}

std::vector<std::vector<Point>> ghost_segment_array_intersection(const Ghost & ghost, const Matrix & segments)
{
  std::vector<std::vector<Point>> intersections(0);
  for (int i = 0; i < segments.rows(); i++)
  {
    intersections.reserve(600);
  }

  for (int i = 0; i < segments.rows(); i++)
  {
    Point p0; p0 << segments(i,0), segments(i,1), segments(i,2);
    Point p1; p1 << segments(i,3), segments(i,4), segments(i,5);

    std::vector<Point> local_intersections =
                ghost_segment_intersection(p0,p1,ghost);

    intersections.push_back(local_intersections);
  }

  return intersections;


}

extern "C" void c_ghost_segment_intersection(double length_x,
                                             double length_y,
                                             double length_z,
                                             double delta_x,
                                             double delta_y,
                                             double delta_z,
                                             double * segments_p,
                                             int segments_rows,
                                             int segments_cols,
                                             int * n_intersections_per_segment_p,
                                             double * intersections_p)
{

  Matrix segments(Eigen::Map<Matrix>(segments_p,segments_cols,segments_rows).transpose());

  Ghost ghost(length_x,length_y,length_z,delta_x,delta_y,delta_z);

  auto intersections = ghost_segment_array_intersection(ghost,segments);


  int kont = 0;

  for (int i = 0; i < segments.rows(); i++)
  {
    n_intersections_per_segment_p[i] = static_cast<int>(intersections[i].size());

    for (const auto & p : intersections[i])
    {
      for (int d =0; d<dim; d++)
      {
        intersections_p[kont]=p(d);
        kont++;
      }
    }
  }
}

extern "C" void c_point_in_detector_view_pyramid(double * cell_p,
                                               const int n_points,
                                               double * points_p,
                                               int * is_inside)
{
    DetectorViewField<Pyramid> dvf(cell_p);

    Matrix points(Eigen::Map<Matrix>(points_p,dim,n_points).transpose());

    std::vector<F> cube = cell_to_pyramid(dvf.cell);

    for (int i = 0; i < n_points; i++)
    {
      P p = {points(i,0),points(i,1),points(i,2)};

      bool is = is_in_convex_poly(p,cube);

      is ? is_inside[i]=1 : is_inside[i]=0;

      //std::cout << "point: " << i << "of " << n_points << std::flush;
      //std::cout << (is ? "inside" : "outside") << std::endl;

    }
}

extern "C" void c_point_in_detector_view_field(double * cell_p,
                                               const int n_points,
                                               double * points_p,
                                               int * is_inside)
{
    DetectorViewField<Cell> dvf(cell_p);

    Matrix points(Eigen::Map<Matrix>(points_p,dim,n_points).transpose());

    std::vector<F> cube = cell_to_cube(dvf.cell);

    for (int i = 0; i < n_points; i++)
    {
      P p = {points(i,0),points(i,1),points(i,2)};

      bool is = is_in_convex_poly(p,cube);

      is ? is_inside[i]=1 : is_inside[i]=0;

      //std::cout << "point: " << i << "of " << n_points << std::flush;
      //std::cout << (is ? "inside" : "outside") << std::endl;

    }
}


//ghost_segment_integral


extern "C" void c_integrate_attenuation_map(double length_x,
                                             double length_y,
                                             double length_z,
                                             double delta_x,
                                             double delta_y,
                                             double delta_z,
                                             double * map_p,
                                             int map_rows,
                                             int map_cols,
                                             double * segments_p,
                                             int segments_rows,
                                             int segments_cols,
                                             double * integral_array){
  //std::cout << "extern C void c_integrate_attenuation_map" << std::endl;

  Matrix att_map(Eigen::Map<Matrix>(map_p,map_cols,map_rows).transpose());

  Matrix segments(Eigen::Map<Matrix>(segments_p,segments_cols,segments_rows).transpose());

  Ghost ghost(length_x,length_y,length_z,delta_x,delta_y,delta_z);


  std::vector<std::vector<Point>> intersections_array = ghost_segment_array_intersection(ghost,segments);

  for (std::size_t k = 0; k < intersections_array.size(); k++)
  {
    double integral = 0;
    std::vector<Point> intersections = intersections_array[k];

    //std::cout << "========= segment(" << k << ") ============" << std::endl;

    for (std::size_t i = 0; i < intersections.size()-1; i++)
    {
      auto p0 = intersections[i];
      auto p1 = intersections[i+1];
      auto b = (p0+p1)/2.;
      int col_id = std::floor((b(0)-ghost.origin[0])/ghost.delta_x);
      col_id  == att_map.cols() ? col_id = att_map.cols()-1 : col_id=col_id;
      col_id  < 0 ? col_id = 0 : col_id=col_id;
      //
      int row_id = std::floor((b(1)-ghost.origin[1])/ghost.delta_y);
      row_id  == att_map.rows() ? row_id = att_map.rows()-1 : row_id=row_id;
      row_id  < 0 ? row_id = 0 : row_id=row_id;

      //col_id  == att_map.cols() ? att_map.cols()-1 : col_id
      double length = (p1-p0).norm();

      //std::cout << "row = " << row_id << ", of " << att_map.rows() << ", col << " << col_id << ", of " << att_map.cols() << ", att = "<< att_map(row_id,col_id) <<  std::endl;

      integral+=att_map(row_id,col_id)*length;

      //std::cout << p0.transpose() << std::endl;
      //std::cout << b.transpose() << std::endl;
      //std::cout << length << std::endl;

      //std::cout << p1.transpose() << std::endl;

    }
    integral_array[k] = integral;
    //std::cout << "INTEGRAL: " << integral << std::endl;
    //std::cout << "========= segment(" << k << ") ============" << std::endl;
  }
}

template<typename T>
double angle_between_three_points(T & p0,
                                  T & p1,
                                  T & p2)
{
  T u = p1-p0;
  T v = p2-p0;

  double prod = v(0)*u(0)+v(1)*u(1);
  double nu = u.norm();
  double nv = v.norm();

  double _ = prod/(nu*nv);

  return acos(_);

}


//const double detector_x x0,
//const double detector_z det_z,
//const double ghost_ly g_ly,
//const double ghost_lz g_lz,
//const double col_ly c_ly
//const int ny ny
//double * x_p x_
//double * y_p y_
//const int nz nz
//double * z_p z_
//double * sxy_p solid_angle_xy_
//double * spatial_response spatial_response
//double * correction_factor correction_factor


extern "C" void c_solid_angle(const double detector_x,
                              const double detector_z,
                              const double ghost_ly,
                              const double ghost_lz,
                              const double col_ly,
                              const int ny,
                              double * x_p,
                              double * y_p,
                              const int nz,
                              double * z_p,
                              double * sxy_p,
                              double * spatial_response,
                              double * correction_factor)
{


  Vector coord_x(Eigen::Map<Vector>(x_p,ny));
  Vector coord_y(Eigen::Map<Vector>(y_p,ny));
  Vector voxel_z(Eigen::Map<Vector>(z_p,nz));
  Vector solid_angle_xy(Eigen::Map<Vector>(sxy_p,ny));

  Vector r3d = Vector::Zero(nz);

  double upper_z = detector_z/2.;
  double lower_z = -detector_z/2.;

  Point2d p1, p2;
  p1 << -ghost_ly/2.-col_ly/2., upper_z;
  p2 << -ghost_ly/2.-col_ly/2., lower_z;

  Point v0;
  v0 << detector_x,-ghost_ly/2.-col_ly/2., 0.;



  double pi = atan(1.)*4.;

  for (int j = 0; j < coord_y.rows() ; j++)//
  {
    double y = coord_y(j);
    double x = coord_x(j);

    double mean_spatial_response = 0;

    for (int k =0; k < voxel_z.rows(); k++)
    {
      double z = voxel_z(k);
      Point2d p0;
      p0 << y , z;


      double solid_angle_yz = angle_between_three_points<Point2d>(p0,p1,p2);
      double solid_angle = 4 * asin( sin(solid_angle_xy(j)/2.) * sin(solid_angle_yz/2.) );
      double local_spatial_response = solid_angle/(4*pi);

      //std::cout << "z = " << z << ", local_spatial_response = " << local_spatial_response << std::endl;

      //mean_correction_factor =

      r3d(k) = local_spatial_response;

      mean_spatial_response+=local_spatial_response;

    }

    double sum_spatial_response = mean_spatial_response;

    //std::cout << "sum_spatial_response = " << mean_spatial_response << std::endl;

    mean_spatial_response = mean_spatial_response/double(nz);

    //std::cout << "mean_spatial_response = " << mean_spatial_response << std::endl;

    spatial_response[j] = mean_spatial_response;

    double mean_correction_factor = 0;

    for (int k =0; k < voxel_z.rows(); k++)
    {
      double z = voxel_z(k);
      Point v2, v1;
      v2 << x, y , z;
      v1 << x, y , 0;

      double alpha_correction = angle_between_three_points<Point>(v0,v1,v2);

      double local_correction = r3d(k)/cos(alpha_correction);

      //std::cout << "z = " << z << ", local_spatial_response = " << r3d(k) << ", cos(alpha_correction) = " << cos(alpha_correction) << ", local_correction = " << local_correction << std::endl;

      mean_correction_factor+=local_correction;
    }

    //std::cout << "sum_correction_factor  = "<< mean_correction_factor << std::endl;

    mean_correction_factor = mean_correction_factor/sum_spatial_response;

    //std::cout << "mean_correction_factor  = "<< mean_correction_factor << std::endl;

    correction_factor[j] = mean_correction_factor;

  }
}*/
