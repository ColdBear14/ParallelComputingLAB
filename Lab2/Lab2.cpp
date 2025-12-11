#include "matrix.h"

int main(int argc, char** argv) {
  
    auto A = readMatrixFromCSV("sequential_matrix.csv");
    auto B = readMatrixFromCSV("parallel_matrix.csv");

    compareMatrix(A, B);

    return 0;
}