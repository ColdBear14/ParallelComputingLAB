#include "matrix.h"

int main(int argc, char** argv) {
  
    auto A = readMatrixFromCSV("sequential_output.csv");
    auto B = readMatrixFromCSV("parallel_output.csv");

    compareMatrix(A, B);

    return 0;
}