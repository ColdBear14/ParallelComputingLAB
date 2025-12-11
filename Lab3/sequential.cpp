#include "matrix.h"

using namespace std;


double calculateOverpressure(double R) {
    double Z = R * pow(YIELD, -1.0/3.0);
    if (Z <= 0) return 0;
    double U = -0.21436 + 1.35034 * log10(Z);
    double logP = 0;
    double u_pow = 1;
    for (int i = 0; i < 9; i++) {
        logP += c[i] * u_pow;
        u_pow *= U;
    }
    return pow(10, logP);
}

int main() {
    vector<vector<double>> grid(N, vector<double>(N, 0.0));
    double start, end;
    start = omp_get_wtime();
    for (int t = 1; t <= 100; t++) {
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                double dx = (i - 2000) * 10.0;
                double dy = (j - 2000) * 10.0;
                double R = sqrt(dx*dx + dy*dy);
                double arrivalTime = R / SPEED_OF_SOUND;
                if (arrivalTime <= t && grid[i][j] == 0) {
                    grid[i][j] = calculateOverpressure(R);
                }
            }
        }
    }
    end = omp_get_wtime();
    cout << "Sequential time: " << (end - start) << " seconds\n";
    writeMatrixToCSV(grid, "sequential_output.csv");
    return 0;
}