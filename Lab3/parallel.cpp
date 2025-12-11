
#include "matrix.h"

using namespace std;


const int NUM_THREADS = 2;

class Task {
public:
    int time;
    Task(int t) : time(t) {}
};

class TaskQueue {
    queue<Task*> q;
    mutex mtx;
    condition_variable cv;
    bool stop = false;

public:
    void enqueue(Task* task) {
        unique_lock<mutex> lock(mtx);
        q.push(task);
        cv.notify_one();
    }

    Task* dequeue() {
        unique_lock<mutex> lock(mtx);
        cv.wait(lock, [this]() { return !q.empty() || stop; });
        if (stop && q.empty()) return nullptr;
        Task* task = q.front();
        q.pop();
        return task;
    }

    void shutdown() {
        unique_lock<mutex> lock(mtx);
        stop = true;
        cv.notify_all();
    }
};

class Worker {
    int id;
    TaskQueue& queue;
    vector<vector<double>>& grid;
    thread t;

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

    void processTimeStep(int t) {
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

public:
    Worker(int id, TaskQueue& q, vector<vector<double>>& g) : id(id), queue(q), grid(g) {
        t = thread([this]() {
            while (true) {
                Task* task = queue.dequeue();
                if (!task) break;
                processTimeStep(task->time);
                delete task;
            }
        });
    }

    void join() {
        if (t.joinable()) t.join();
    }
};

int main() {
    vector<vector<double>> grid(N, vector<double>(N, 0.0));
    TaskQueue queue;
    vector<Worker*> workers;

    for (int i = 0; i < NUM_THREADS; i++) {
        workers.push_back(new Worker(i, queue, grid));
    }

    double start, end;
    start = omp_get_wtime();
    for (int t = 1; t <= 100; t++) {
        queue.enqueue(new Task(t));
    }

    queue.shutdown();

    for (auto w : workers) {
        w->join();
        delete w;
    }
    end = omp_get_wtime();
    cout << "Parallel time: " << (end - start) << " seconds\n";

    writeMatrixToCSV(grid, "parallel_output.csv");

    return 0;
}