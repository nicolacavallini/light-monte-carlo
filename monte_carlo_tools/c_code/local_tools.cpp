#include "local_tools.h"
#include <list>

#include <iostream>

#include <cmath>
#include <numeric>  // for std::accumulate
#include <chrono>
#include <pthread.h>


extern "C" void c_cos(int n_, double * x_p, double * y_p)
{
    Vector x(Eigen::Map<Vector>(x_p,n_));
    Vector y(Eigen::Map<Vector>(y_p,n_));

    y = Eigen::cos(x.array());

    Eigen::Map<Vector>( y_p, n_) =   y;
}

extern "C" void c_monte_carlo(){
  std::cout << "Hello from C++ montecarlo!" << std::endl;
}

std::vector<double> linspace(double start, double stop, size_t num)
{
    std::vector<double> result;
    result.reserve(num);

    if (num == 0) return result;       // empty
    if (num == 1) {                    // single point
        result.push_back(start);
        return result;
    }

    double step = (stop - start) / (num - 1);

    for (size_t i = 0; i < num; ++i) {
        result.push_back(start + step * i);
    }

    // Ensure exact stop value (avoids floating-point rounding)
    result.back() = stop;

    return result;
}

const int dim = 2;

template <typename T, std::size_t N>
void print_array(const std::array<T, N>& arr)
{
    std::cout << "[ ";
    for (std::size_t i = 0; i < N; ++i)
    {
        std::cout << arr[i];
        if (i < N - 1)
            std::cout << ", ";
    }
    std::cout << " ]" << std::endl;
}

template <typename T, std::size_t N>
std::array<T, N> minus(const std::array<T, N>& arr0,
                       const std::array<T, N>& arr1)
{
    std::array<T, N> arr2 = {{0,0}};
    for (std::size_t i = 0; i < N; ++i)
    {
        arr2[i] = arr0[i] -arr1[i];
    }

    return arr2;
}

template <typename T, std::size_t N>
double dot(const std::array<T, N>& arr0,
           const std::array<T, N>& arr1)
{
    double out = 0;
    for (std::size_t i = 0; i < N; ++i)
    {
        out += arr0[i]*arr1[i];
    }

    return out;
}


bool ray_collide_circle(const std::array<double, dim> &E,
                        const std::array<double, dim> &L,
                        const std::array<double, dim> &C,
                        const double r)
{

    //std::cout << "r = " << r << std::endl;
    //print_array(E);
    //print_array(L);

    auto d = minus(L,E);
    auto f = minus(E,C);

    double a = dot(d,d) ;
    double b = 2*dot(f, d ) ;
    double c = dot(f, f ) - r*r ;

    double discriminant = b*b-4*a*c;
    if( discriminant < 0 )
    {
      //std::cout << "// no intersection" << std::endl;
      return false;
    }
    else
    {
      // ray didn't totally miss sphere,
      // so there is a solution to
      // the equation.

      discriminant = sqrt( discriminant );
      // either solution may be on or off the ray so need to test both
      // t1 is always the smaller value, because BOTH discriminant and
      // a are nonnegative.
      
      double t1 = (-b - discriminant)/(2*a);
      double t2 = (-b + discriminant)/(2*a);
      // 3x HIT cases:
      //          -o->             --|-->  |            |  --|->
      // Impale(t1 hit,t2 hit), Poke(t1 hit,t2>1), ExitWound(t1<0, t2 hit),
      //
      // 3x MISS cases:
      //       ->  o                     o ->              | -> |
      // FallShort (t1>1,t2>1), Past (t1<0,t2<0), CompletelyInside(t1<0, t2>1)
      
      if( t1 >= 0 && t1 <= 1 )
      {
          // t1 is the intersection, and it's closer than t2
          // (since t1 uses -b - discriminant)
          // Impale, Poke
          return true ;
      }
      // here t1 didn't intersect so we are either started
      // inside the sphere or completely past it
      if( t2 >= 0 && t2 <= 1 )
      {
          // ExitWound 
          return false ;// IN GENERAL THIS SHOULD BE TRUE, 
                        // I HAVE ALREADY COUNTED THE PARTICLE 
                        // ENTERING
      }
      // no intn:
      // FallShort, Past, CompletelyInside
      return false ;
    }
    //return false;
}


extern "C" void c_segment_hit_circle(int n_steps, int n_particles, 
                                              double * x_h_p, double * y_h_p,
                                              double delta_y, int n_circles, double x_section, 
                                              int * n_exits_per_cell_p)
{

  

  auto t0 = std::chrono::high_resolution_clock::now();

  auto y_centers = linspace(-1,1,n_circles);

  for (int c = 0; c < n_circles; ++c)
  {

    std::array<double,dim> C = {{x_section,y_centers[c]}};

    for (int s = 0; s < n_steps-1; ++s)
    {
      for (int p= 0; p < n_particles; ++p)
      { 
        int coord_id = s*n_particles+p;
        int coord_id_1 = (s+1)*n_particles+p;

        double x0 = x_h_p[coord_id];
        double y0 = y_h_p[coord_id];
        double x1 = x_h_p[coord_id_1];
        double y1 = y_h_p[coord_id_1];
          
        std::array<double,dim> L = {{x1,y1}};
        std::array<double,dim> E = {{x0,y0}};
        double r = delta_y/2.;
        auto hit = ray_collide_circle(E,L,C,r);
        if (hit)
        {
          n_exits_per_cell_p[c] = n_exits_per_cell_p[c] + 1;
        }
      }
    }
  }

  auto t1 = std::chrono::high_resolution_clock::now();    
  std::chrono::duration<double> elapsed = t1 - t0;

  std::cout << "c ++ timing: " << elapsed.count() << " seconds\n";

}

extern "C" void c_history_boundary_intersection(int n_steps, 
                                                int n_particles, double * x_h_p, double * y_h_p,
                                                double delta_y, int n_grid_cells, double x_section, int * n_exits_per_cell_p)
{

  Matrix x_histories(Eigen::Map<Matrix>(x_h_p,n_particles,n_steps).transpose());
  Matrix y_histories(Eigen::Map<Matrix>(y_h_p,n_particles,n_steps).transpose());

  //std::cout << "n_particles = " << n_particles << std::endl;// cols
  //std::cout << "n_steps = " << n_steps << std::endl;// rows

  //std::cout << x_histories << std::endl;

  Vector_int n_exits_per_cell(Eigen::Map<Vector_int>(n_exits_per_cell_p,n_grid_cells));

  //std::cout << n_exits_per_cell << std::endl;

  ;

  // Start measuring time
  auto start = std::chrono::high_resolution_clock::now();
  
  double y_boundary = -1.;

  for (int p = 0; p < n_particles; p++)
  {
    
    for (int s = 1; s<n_steps; s++)

    {
      double x0 = x_histories(s-1,p);
      double y0 = y_histories(s-1,p);
      double x1 = x_histories(s,p);
      double y1 = y_histories(s,p);
      
      double length_segment = std::sqrt( (x1-x0)*(x1-x0) + (y1-y0)*(y1-y0) );
      if (length_segment < 1e-12)
      {
        //std::cout << "Warning: zero-length segment for particle " << p << " step " << s << std::endl;
        continue;
      }

      //std::cout << "particle " << p << " step " << s << " from (" << x0 << "," << y0 << ") to (" << x1 << "," << y1 << ")" << std::endl;

        
    
      bool forward_condition = x1 > x_section && x0 <= x_section;
      bool backward_condition = x1 <= x_section && x0 > x_section;

      if (forward_condition || backward_condition)
      {
        double t = (x_section-x0)/(x1-x0);
        double y = y0 + t*(y1-y0);
        
        int cell_id = std::floor((y-y_boundary)/delta_y);
        
        //std::cout << "particle " << p << " step " << s << " exit at (1," << y << ")" << ", cell_id = " << cell_id<< std::endl;
        if (cell_id >= 0 && cell_id < n_grid_cells)
          n_exits_per_cell(cell_id)++;
        
      }
    }

    Eigen::Map<Vector_int>( n_exits_per_cell_p, n_grid_cells) =   n_exits_per_cell;

  }

  // End measuring time
  auto stop = std::chrono::high_resolution_clock::now();

  std::chrono::duration<double> elapsed = stop - start;

  std::cout << "time taken to evaluete fluxes: " << elapsed.count() << " seconds\n";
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
      //std::cout << "=====" << std::endl;
      double x0 = x_histories(s-1,p);
      double y0 = y_histories(s-1,p);
      double x1 = x_histories(s,p);
      double y1 = y_histories(s,p);

      
      if (x1 > x_section && x0 <= x_section)
      {
        double length_segment = std::sqrt( (x1-x0)*(x1-x0) + (y1-y0)*(y1-y0) );
        double flux = ((x1-x0)*nx+(y1-y0)*ny)/(length_segment);
        
        double t = (x_section-x0)/(x1-x0);
        double y = y0 + t*(y1-y0);
        
        int cell_id = std::floor((y-y_boundary)/delta_y);

        //std::cout << "particle " << p << " step " << s << " segment length = " << length_segment << " flux = " << flux << ", cell_id = " << cell_id << std::endl;
        
        if (cell_id >= 0 && cell_id < n_grid_cells)
            flux_per_cell(cell_id) += flux;
                    
      }
      //std::cout << "=====" << std::endl;
    }

    Eigen::Map<Vector>( flux_per_cell_p, n_grid_cells) = flux_per_cell;

  }
    //Vector x(Eigen::Map<Vector>(x_p,n_));
    //Vector y(Eigen::Map<Vector>(y_p,n_));
    //y = Eigen::cos(x.array());
    //Eigen::Map<Vector>( y_p, n_) =   y;
}