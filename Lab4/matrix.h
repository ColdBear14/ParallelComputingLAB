#ifndef MATRIX_H
#define MATRIX_H

#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <algorithm>
#include <iostream>
#include <vector>
#include <queue>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <cmath>
#include <omp.h>


using namespace std;

extern const int N = 4000;

extern const double YIELD = 5e9; 
extern const double SPEED_OF_SOUND = 343; 

const double c[9] = {2.611369, -1.690128, 0.00805, 0.336743, -0.005162, -0.080923, -0.004785, 0.007930, 0.000768};

extern std::vector<std::vector<double>> readMatrixFromCSV(const std::string& filename) {
    std::vector<std::vector<double>> matrix(N, std::vector<double>(N, 0.0));
    std::ifstream file(filename);
    std::string line;
    
    if (!file.is_open()) {
        std::cerr << "Error: Cannot open file " << filename << std::endl;
        return matrix;
    }
    
    int row = 0;
    while (std::getline(file, line) && row < N) {
        std::stringstream ss(line);
        std::string cell;
        int col = 0;
        
        while (std::getline(ss, cell, ',') && col < N) {
            try {
                matrix[row][col] = std::stod(cell);
            } catch (const std::exception& e) {
                matrix[row][col] = 0.0;
            }
            col++;
        }
        row++;
    }
    
    std::cout << "Read " << row << " rows from " << filename << std::endl;
    file.close();
    return matrix;
}

extern void writeMatrixToCSV(const std::vector<std::vector<double>>& grid, const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Cannot create file " << filename << std::endl;
        return;
    }
    
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            file << grid[i][j];
            if (j < N - 1) file << ",";
        }
        file << "\n";
    }
    file.close();
    std::cout << "Results written to " << filename << std::endl;
}

extern void compareMatrix(const vector<vector<double>>& A, const vector<vector<double>>& B) {
    if (A.size() != B.size() || A[0].size() != B[0].size()) {
        cout << "Ma trận có kích thước khác nhau." << endl;
        return;
    }
    int n = A.size();
    int index = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (abs(A[i][j] - B[i][j]) > 1e-4) {
                cout << "Ma trận khác nhau tại vị trí (" << i << ", " << j << "): "
                     << A[i][j] << " != " << B[i][j] << endl;
                ++index;
            }
        }
    }
    if(index == 0) cout << "Hai ma trận bằng nhau." << endl;
    else cout << "Hai ma trận khác nhau "<< index << endl;
};

extern double calculateOverpressure(double R) {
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

extern vector<vector<double>> sequentialF(){
    
    vector<vector<double>> grid(N, vector<double>(N, 0.0));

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

    return grid;
}

#endif /* MATRIX_H */