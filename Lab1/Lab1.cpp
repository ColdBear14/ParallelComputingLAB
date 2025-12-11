#include <stdio.h>
#include <omp.h>
#include <iostream>
#include <vector>
#include <fstream>
#include <string>
#include "matrix.h"

using namespace std;


vector<vector<double>> Kernel = {
        {0.05, 0.1, 0.05},
        {0.1, 0.4, 0.1},
        {0.05, 0.1, 0.05}
};

void ConvolutionS(const vector<vector<double>>& input, vector<vector<double>>& output, vector<vector<double>> kernel) {
    int rows = input.size();
    int cols = input[0].size();
    int kSize = kernel.size();
    int padding = kSize / 2;
    
    output.resize(rows, vector<double>(cols, 30.0f));
    
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            double sum = 0.0f;
            for (int ki = 0; ki < kSize; ++ki) {
                for (int kj = 0; kj < kSize; ++kj) {
                    int input_i = i + ki - padding;
                    int input_j = j + kj - padding;
                    
                    if (input_i >= 0 && input_i < rows && input_j >= 0 && input_j < cols) {
                        sum += input[input_i][input_j] * kernel[ki][kj];
                    }
                    else {
                        sum += 30.0f * kernel[ki][kj];
                    }
                }
            }
            output[i][j] = sum;
        }
    }
}

void ConvolutionP(const vector<vector<double>>& input, vector<vector<double>>& output, vector<vector<double>> kernel) {
    int rows = input.size();
    int cols = input[0].size();
    int kSize = kernel.size();
    int padding = kSize / 2;

    output.resize(rows, vector<double>(cols, 30.0f));

        
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            double sum = 0.0f;
            for (int ki = 0; ki < kSize; ++ki) {
                for (int kj = 0; kj < kSize; ++kj) {
                    int input_i = i + ki - padding;
                    int input_j = j + kj - padding;
                    
                    if (input_i >= 0 && input_i < rows && input_j >= 0 && input_j < cols) {
                        sum += input[input_i][input_j] * kernel[ki][kj];
                    }
                    else {
                        sum += 30.0f * kernel[ki][kj];
                    }
                }
            }
            output[i][j] = sum;
        }
    }
}

void ConvolutionTiled(const vector<vector<double>>& input, vector<vector<double>>& output, const vector<vector<double>>& kernel, int tileSize = 32) {
    int rows = input.size();
    int cols = input[0].size();
    int kSize = kernel.size();
    int padding = kSize / 2;
    
    output.resize(rows, vector<double>(cols, 30.0f));
    
    #pragma omp parallel for collapse(2) schedule(dynamic, 1)
    for (int ti = 0; ti < rows; ti += tileSize) {
        for (int tj = 0; tj < cols; tj += tileSize) {
            for (int i = ti; i < min(ti + tileSize, rows); ++i) {
                for (int j = tj; j < min(tj + tileSize, cols); ++j) {
                    double sum = 0.0f;
                    for (int ki = 0; ki < kSize; ++ki) {
                        for (int kj = 0; kj < kSize; ++kj) {
                            int input_i = i + ki - padding;
                            int input_j = j + kj - padding;
                            
                            if (input_i >= 0 && input_i < rows && input_j >= 0 && input_j < cols) {
                                sum += input[input_i][input_j] * kernel[ki][kj];
                            }
                            else {
                                sum += 30.0f * kernel[ki][kj];
                            }
                        }
                    }
                    output[i][j] = sum;
                }
            }
        }
    }
}

int main(int argc, char* argv[]) 
{
    vector<vector<double>> inputMatrix(4000, vector<double>(4000, 0.0));
    inputMatrix = readMatrixFromCSV("heat_matrix.csv");

    vector<vector<double>> outputMatrixS(4000, vector<double>(4000, 0.0));
    vector<vector<double>> outputMatrixP(4000, vector<double>(4000, 0.0));

    double start, end;

    start = omp_get_wtime();
    for(int i = 0; i < 100; i++) {
        ConvolutionS(inputMatrix, outputMatrixS, Kernel);
    }
    end = omp_get_wtime();
    cout << "Time taken for sequential convolution (run " << 100 << "): " << (end - start) << " seconds" << endl;

    start = omp_get_wtime();
    for(int i = 0; i < 100; i++) {
        ConvolutionP(inputMatrix, outputMatrixP, Kernel);
    }
    end = omp_get_wtime();
    cout << "Time taken for parallel convolution 1(run " << 100 << "): " << (end - start) << " seconds" << endl;

    start = omp_get_wtime();
    for(int i = 0; i < 100; i++) {
        ConvolutionTiled(inputMatrix, outputMatrixP, Kernel, 16);
    }
    end = omp_get_wtime();
    cout << "Time taken for parallel convolution 2(run " << 100 << "): " << (end - start) << " seconds" << endl;


    start = omp_get_wtime();
    ConvolutionS(inputMatrix, outputMatrixS, Kernel);
    end = omp_get_wtime();
    cout << "Time taken for sequential convolution: " << (end - start) << " seconds" << endl;

    start = omp_get_wtime();
    ConvolutionP(inputMatrix, outputMatrixP, Kernel);
    end = omp_get_wtime();
    cout << "Time taken for parallel convolution 1: " << (end - start) << " seconds" << endl;

    cout<< "Comparing results of sequential and parallel convolution 1:" << endl;
    compareMatrix(outputMatrixS, outputMatrixP);


    start = omp_get_wtime();
    ConvolutionTiled(inputMatrix, outputMatrixP, Kernel, 32);
    end = omp_get_wtime();
    cout << "Time taken for parallel convolution 2: " << (end - start) << " seconds" << endl;
 
    cout<< "Comparing results of sequential and parallel convolution 2:" << endl;
    compareMatrix(outputMatrixS, outputMatrixP);
    
    return 0;
}