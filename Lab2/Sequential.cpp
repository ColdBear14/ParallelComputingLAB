#include "matrix.h"
#include <omp.h>

extern void diffuse_sequential(std::vector<std::vector<double>>& grid, const Wind& wind) {
    std::vector<std::vector<double>> current_grid(N+2, std::vector<double>(N+2, 0.0));
    std::vector<std::vector<double>> next_grid(N+2, std::vector<double>(N+2, 0.0));

    for (int i = 0; i < N; i++){
        for (int j = 0; j < N; j++){
            current_grid[i+1][j+1] = grid[i][j];
        }
    }
    
    for (int iter = 0; iter < iterations; ++iter) {
        int uncontaminated = 0;
        
        for (int i = 1; i < N + 1; ++i) {
            for (int j = 1; j < N + 1; ++j) {
                // Diffusion term (Laplacian)
                double diffusion = D * ((current_grid[i+1][j] - 2*current_grid[i][j] + current_grid[i-1][j])/(dx * dx) 
                                    +   (current_grid[i][j+1] - 2*current_grid[i][j] + current_grid[i][j-1])/(dy * dy));
                
                // Advection term (wind)
                double advection = wind.u * (current_grid[i][j] - current_grid[i-1][j]) / (dx)
                                + wind.v * (current_grid[i][j] - current_grid[i][j-1]) / (dy);
                
                // Decay term
                double decay = (lambda + k) * current_grid[i][j];
                
                // Update equation
                double update = current_grid[i][j] + dt * (diffusion - advection - decay);
                next_grid[i][j] = update;
                

                if (update < 1e-6) {
                    uncontaminated++;
                }
            }
        }

        std::swap(current_grid, next_grid);
                
        if (iter % 10 == 0) {
            std::cout << "Iteration " << iter + 1 << ": " 
                      << uncontaminated << " uncontaminated cells" << std::endl;
        }
    }

    for (int i = 0; i < N; i++){
        for (int j = 0; j < N; j++){
            grid[i][j] = current_grid[i+1][j+1];
        }
    }
}

int main() {
    Wind wind(3.3, 1.4);
    double start, end;

    auto grid = readMatrixFromCSV("radioactive_matrix.csv");
    
    start = omp_get_wtime();
    diffuse_sequential(grid, wind);
    end = omp_get_wtime();
    
    std::cout << "Sequential version completed in " 
              << (end - start) << " seconds" << std::endl;
    
    writeMatrixToCSV(grid, "sequential_matrix.csv");
    
    return 0;
}