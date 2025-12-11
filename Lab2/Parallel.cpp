#include "matrix.h"
#include <mpi.h>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (N % size != 0) {
        if (rank == 0) {
            std::cerr << "Error: N must be divisible by the number of processes" << std::endl;
        }
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    Wind wind(3.3, 1.4);
    int rows_per_proc = N / size;  // Chia N rows, không chia padding
    int local_rows = rows_per_proc + 2;  // +2 cho ghost rows
    
    // Double buffering
    std::vector<std::vector<double>> current_grid(local_rows, std::vector<double>(N+2, 0.0));
    std::vector<std::vector<double>> next_grid(local_rows, std::vector<double>(N+2, 0.0));

    std::vector<std::vector<double>> full_grid;
    if (rank == 0) {
        full_grid = readMatrixFromCSV("radioactive_matrix.csv");
        if (full_grid.empty()) {
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    // Scatter data - chỉ scatter phần data thực (N rows), không scatter padding
    std::vector<double> send_buffer(N * (N+2));  // Buffer cho N rows
    std::vector<double> recv_buffer(rows_per_proc * (N+2));
    
    if (rank == 0) {
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N+2; ++j) {
                if (j >= 1 && j <= N) {  // Chỉ copy data thực, để padding = 0
                    send_buffer[i * (N+2) + j] = full_grid[i][j-1];
                } else {
                    send_buffer[i * (N+2) + j] = 0.0;  // Padding
                }
            }
        }
    }

    MPI_Scatter(send_buffer.data(), rows_per_proc * (N+2), MPI_DOUBLE,
                recv_buffer.data(), rows_per_proc * (N+2), MPI_DOUBLE,
                0, MPI_COMM_WORLD);

    // Copy received data vào current_grid (bỏ qua ghost rows)
    for (int i = 0; i < rows_per_proc; ++i) {
        for (int j = 0; j < N+2; ++j) {
            current_grid[i + 1][j] = recv_buffer[i * (N+2) + j];
        }
    }

    double start = MPI_Wtime();
    MPI_Request requests[4];
    
    for (int iter = 0; iter < iterations; ++iter) {
        // Exchange ghost rows
        if (rank > 0) {
            MPI_Isend(current_grid[1].data(), N+2, MPI_DOUBLE, rank - 1, 0, MPI_COMM_WORLD, &requests[0]);
            MPI_Irecv(current_grid[0].data(), N+2, MPI_DOUBLE, rank - 1, 1, MPI_COMM_WORLD, &requests[1]);
        }
        
        if (rank < size - 1) {
            MPI_Isend(current_grid[local_rows - 2].data(), N+2, MPI_DOUBLE, rank + 1, 1, MPI_COMM_WORLD, &requests[2]);
            MPI_Irecv(current_grid[local_rows - 1].data(), N+2, MPI_DOUBLE, rank + 1, 0, MPI_COMM_WORLD, &requests[3]);
        }

        // Wait for communications
        if (rank > 0 && rank < size - 1) {
            MPI_Waitall(4, requests, MPI_STATUSES_IGNORE);
        } else if (rank > 0) {
            MPI_Waitall(2, requests, MPI_STATUSES_IGNORE);
        } else if (rank < size - 1) {
            MPI_Waitall(2, &requests[2], MPI_STATUSES_IGNORE);
        }

        // Calculate interior points
        for (int i = 1; i < local_rows - 1; ++i) {
            for (int j = 1; j < N + 1; ++j) {
                // Diffusion term (Laplacian)
                double diffusion = D * (
                    (current_grid[i+1][j] - 2.0 * current_grid[i][j] + current_grid[i-1][j]) / (dx * dx) + 
                    (current_grid[i][j+1] - 2.0 * current_grid[i][j] + current_grid[i][j-1]) / (dy * dy)
                );
                
                // Advection term (wind)
                double advection = wind.u * (current_grid[i][j] - current_grid[i-1][j]) / dx
                                + wind.v * (current_grid[i][j] - current_grid[i][j-1]) / dy;
                
                // Decay term
                double decay = (lambda + k) * current_grid[i][j];
                
                // Update equation
                double update = current_grid[i][j] + dt * (diffusion - advection - decay);
                next_grid[i][j] = update;
            }
        }

        std::swap(current_grid, next_grid);

        // Count uncontaminated
        int local_uncontaminated = 0;
        for (int i = 1; i < local_rows - 1; ++i) {
            for (int j = 1; j < N + 1; ++j) {
                if (current_grid[i][j] < 1e-6) {
                    local_uncontaminated++;
                }
            }
        }

        int total_uncontaminated = 0;
        MPI_Reduce(&local_uncontaminated, &total_uncontaminated, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);

        if (rank == 0 && iter % 10 == 0) {
            std::cout << "Iteration " << iter + 1 << ": " << total_uncontaminated << " uncontaminated cells" << std::endl;
        }
    }

    double end = MPI_Wtime();
    
    if (rank == 0) {
        std::cout << "Parallel version completed in " << (end - start) << " seconds" << std::endl;
    }

    // Gather results - chỉ gather phần data thực (không có ghost rows)
    std::vector<double> gather_buffer;
    if (rank == 0) {
        gather_buffer.resize(N * N);
    }
    
    std::vector<double> send_results(rows_per_proc * N);
    for (int i = 0; i < rows_per_proc; ++i) {
        for (int j = 0; j < N; ++j) {
            send_results[i * N + j] = current_grid[i + 1][j + 1];
        }
    }
    
    MPI_Gather(send_results.data(), rows_per_proc * N, MPI_DOUBLE,
               gather_buffer.data(), rows_per_proc * N, MPI_DOUBLE,
               0, MPI_COMM_WORLD);

    if (rank == 0) {
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                full_grid[i][j] = gather_buffer[i * N + j];
            }
        }
        writeMatrixToCSV(full_grid, "parallel_matrix.csv");
    }

    MPI_Finalize();
    return 0;
}