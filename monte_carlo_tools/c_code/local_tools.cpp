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

constexpr size_t NUM_THREADS = 8;

struct ThreadArg {
  int start;
  int end;
  int h_step;
  int n_particles;
  double* x_h_p;
  double* y_h_p;
  //double x0;
  //double y0;
  //double x1;
  //double y1;
  double* length;
  //  u128* out;  // where to store this thread's partial
};


void* add_segment(void* arg_ptr) {
    ThreadArg* a = static_cast<ThreadArg*>(arg_ptr);
    double local = 0;
    for (int i = a->start; i < a->end; ++i) 
    {

        int coord_id = a->h_step*a->n_particles+i;
        int coord_id_1 = (a->h_step+1)*a->n_particles+i;


        double x0 = a->x_h_p[i];
        double y0 = a->y_h_p[i];

        double x1 = a->x_h_p[i+1];
        double y1 = a->y_h_p[i+1];


        local += std::sqrt((x1-x0)*(x1-x0)+(y1-y0)*(y1-y0));
    }
    *(a->length) = local;
    return nullptr;
}


extern "C" void c_history_circle_intersection_parallel(int n_steps, int n_particles, 
                                              double * x_h_p, double * y_h_p,
                                              double delta_y, int n_circles, double x_section, int * n_exits_per_cell_p)
{

  auto t0 = std::chrono::high_resolution_clock::now();

  auto y_centers = linspace(-1,1,n_circles);

  double avg(0.);

  for (int c = 0; c < n_circles; ++c)
  {
    std::vector<double> length_list(n_particles,0.);

    std::vector<pthread_t> threads(NUM_THREADS);
    std::vector<ThreadArg> args(NUM_THREADS);
    std::vector<double>    partials(NUM_THREADS, 0);

    int base = n_particles / NUM_THREADS;
    int rem  = n_particles % NUM_THREADS;
    
    
    for (int s = 0; s < n_steps-1; ++s)
    {
      //for (int p= 0; p < n_particles; ++p)

      for (size_t t = 0; t < NUM_THREADS; ++t)
      {

        int cur  = 0;

        int chunk = base + (t < rem ? 1 : 0); // spread remainder
        args[t] = ThreadArg{cur, cur + chunk, s,n_particles, x_h_p, y_h_p,  &partials[t]};
        cur += chunk;

        pthread_create(&threads[t], nullptr, &add_segment, &args[t]);
      }

      for (size_t t = 0; t < NUM_THREADS; ++t) 
      {
        pthread_join(threads[t], nullptr);
      }      
        

    }

    //if (c == n_circles-1)
    //{
    //  double sum = std::accumulate(length_list.begin(), length_list.end(), 0.0);
    //  avg = sum / length_list.size();
    //}
  }

  auto t1 = std::chrono::high_resolution_clock::now();

    
  std::chrono::duration<double> elapsed = t1 - t0;

  std::cout << "parallel average = " << avg << std::endl;

  std::cout << "parallel c ++ timing: " << elapsed.count() << " seconds\n";

}

extern "C" void c_history_circle_intersection(int n_steps, int n_particles, 
                                              double * x_h_p, double * y_h_p,
                                              double delta_y, int n_circles, double x_section, int * n_exits_per_cell_p)
{

  

  auto t0 = std::chrono::high_resolution_clock::now();

  auto y_centers = linspace(-1,1,n_circles);

  double avg(0.);

  for (int c = 0; c < n_circles; ++c)
  {
    std::vector<double> length_list(n_particles,0.);


    for (int s = 0; s < n_steps-1; ++s)
    {
      for (int p= 0; p < n_particles; ++p)
    //for (int s = 2; s < 3; ++s)
    //{
    //  for (int p = 1; p < 2; ++p)
      {
        int coord_id = s*n_particles+p;
        int coord_id_1 = (s+1)*n_particles+p;

        double x0 = x_h_p[coord_id];
        double y0 = y_h_p[coord_id];

        double x1 = x_h_p[coord_id_1];
        double y1 = y_h_p[coord_id_1];

        length_list[p] = length_list[p] + std::sqrt((x1-x0)*(x1-x0)+(y1-x0)*(y1-x0));
      }
    }

    if (c == n_circles-1)
    {
      double sum = std::accumulate(length_list.begin(), length_list.end(), 0.0);
      avg = sum / length_list.size();
    }
  }

  auto t1 = std::chrono::high_resolution_clock::now();

    
  std::chrono::duration<double> elapsed = t1 - t0;

  std::cout << "average = " << avg << std::endl;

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