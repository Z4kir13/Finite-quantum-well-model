#include <iostream>
#include <cmath>
#include <vector>
#include "matplotlibcpp.h"

namespace graph = matplotlibcpp;

constexpr double hbar = 1.054e-34;
constexpr double nano = 1e-9;
double L;

int main() {
    std::cout << "Enter the length of the well in meters" << std::endl;
    std::cin >> L;
    L = L * nano;
    std::cout << "Enter the potential of the  finite quantum well in eV" << std::endl;
    double V0;
    std::cin >> V0;
    V0 = V0 * 1.602e-19;
    constexpr double m = 9.109e-31;
    constexpr double e = 1.602e-19;
    int grid_size = 2000; // to draw for intersections points 
    double z0 = std::sqrt(2 * m * V0) / hbar * (L / 2);
    const int n = std::floor(2 * z0 / 3.14) + 1; // number of bound states

    std::vector<double> tan_curve(grid_size, NAN);
    std::vector<double> quadratic_curve(grid_size, NAN);
    std::vector<double> z(n, 0.0);
    std::vector<double> tan_sol(n, NAN);           
    std::vector<double> angle(grid_size, NAN);
    std::vector<double> K(n, 0.0); // stores for the only the bound states
    std::vector<double> E(n, 0.0);

    double z1 = 0.0;
    double y1 = 0.0;
    double y2 = 0.0;
    double previous_diff = -1.0;
    int idx = 1;
    static int count = 0;

    for (int i = 1; i < grid_size; i++) {
        z1 = (z0 * i) / grid_size; // slices z0 across x axis                     // this part is to find z numerically
        y1 = std::tan(z1);
        y2 = std::sqrt((z0 / z1) * (z0 / z1) - 1);
        double diff = y1 - y2;

        angle[i] = z1; // writes z1 values to the angle
        tan_curve[i] = (y1 >= 0 && y1 <= z0 * 1.5) ? y1 : NAN;   // checks the valdity of tangent  // idx tracks the bound state found
        quadratic_curve[i] = y2;                        
        // we need this as we cannot get actual zero
        // difference cannot go from negative to positive without crossing zero
        // and z1 is the crossing point
        
        if (previous_diff <= 0 && diff >= 0 && (diff - previous_diff) < 10.0 && idx < n) {  // diff - previous difference calculates that if it  was a smooth crossing or not
            z[idx] = z1; // saves the intersection point for the bound state
            count= count+1;
            tan_sol[idx] = y1;                    
            idx = idx + 2;
        }
        previous_diff = diff; // updates the difference
    }

    for (int i = 1; i < n; i = i + 2) {
        K[i] = 2 * z[i] / L;
    }
    for (int i = 1; i < n; i = i + 2) {
        E[i] = std::pow(hbar, 2) * std::pow(K[i], 2) / (2 * m);
    }

    std::cout << "Number of bound states found: " << count << std::endl;
    
    graph::plot(angle, tan_curve, "b-");
    graph::plot(angle, quadratic_curve, "r-");
    graph::plot(z, tan_sol, "ko");
    graph::ylim(0.0, z0);
    graph::xlabel("angle (z)");
    graph::ylabel("tan(z) and sqrt((z0/z)^2 - 1)");
    graph::title("Finite Quantum Well: Even State Solutions");
    graph::grid(true);
    graph::show();
}





