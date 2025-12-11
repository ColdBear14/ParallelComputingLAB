#include "matrix.h"
#include <mpi.h>

using namespace std;

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    double total_time = 0.0;

    vector<double> local_grid(N * N, 0.0);

    for(int i = 0; i < 100; i++) {

        local_grid.assign(N * N, 0.0);

        int steps_per_proc = 100 / size;
        int remainder = 100 % size;

        int start_t, end_t;
        if (rank < remainder) {
            start_t = rank * (steps_per_proc + 1) + 1;
            end_t = start_t + steps_per_proc;
        } else {
            start_t = rank * steps_per_proc + remainder + 1;
            end_t = start_t + steps_per_proc - 1;
        }

        if (start_t > 100) {
            start_t = 0;
            end_t = -1;
        }

        double start_time = MPI_Wtime();

        for (int t = start_t; t <= end_t; t++) {

            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {

                    int idx = i * N + j;
                    if (local_grid[idx] != 0.0) continue;

                    double dx = (i - 2000) * 10.0;

                    double dy = (j - 2000) * 10.0;

                    double R = sqrt(dx*dx + dy*dy);

                    double arrivalTime = R / SPEED_OF_SOUND;

                    if (arrivalTime <= t) {
                        local_grid[idx] = calculateOverpressure(R);
                    }
                }
            }
        }

        vector<double> global_grid_flat;
        if (rank == 0) {
            global_grid_flat.resize(N * N);
        }

        // MPI_Reduce hoạt động chính xác trên mảng 1 chiều liên tục
        // MPI_Reduce(local_grid.data(), 
        //         rank == 0 ? global_grid_flat.data() : NULL, 
        //         N * N, 
        //         MPI_DOUBLE, 
        //         MPI_MAX, 
        //         0, 
        //         MPI_COMM_WORLD);
        
        double end_time = MPI_Wtime();
        double duration = end_time - start_time;
        total_time += duration;       
        
        MPI_Barrier(MPI_COMM_WORLD);

        if(rank == 0){
            cout << "Lan chay " << (i + 1) << ": " << duration << " s" << endl;
        }    
    }

    if (rank == 0) {
        std::cout << "Parallel MPI: " << total_time << " s" << std::endl;
    }
    
    // if(rank == 0) {
    //     cout << "=================================" << endl;
    //     vector<vector<double>> global_grid_2d(N, vector<double>(N));
    //     for (int i = 0; i < N; i++) {
    //         for (int j = 0; j < N; j++) {
    //             global_grid_2d[i][j] = global_grid_flat[i * N + j];
    //         }
    //     }

    //     vector<vector<double>> sequential = sequentialF();
        
    //     compareMatrix(global_grid_2d, sequential);
    // }

    MPI_Finalize();

    return 0;
}