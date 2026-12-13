#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <string>
#include <algorithm>
#include <iomanip>

struct CosmoParams {
    double H0;
    double Omega_r;
    double Omega_m;
    double Omega_Lambda;
    double a_init;
    std::string name;
};

double get_accel(double a, const CosmoParams& p) {
    double h2 = p.H0 * p.H0;
    return h2 * (-p.Omega_r / (a * a * a)
                 - 0.5 * p.Omega_m / (a * a)
                 + p.Omega_Lambda * a);
}

// Residuo relativo de la primera ecuacion de Friedmann
double friedmann_residual(double a, double v, const CosmoParams& p) {
    double Omega_k = 1.0 - (p.Omega_r + p.Omega_m + p.Omega_Lambda);
    double rhs = p.Omega_r / (a * a)
               + p.Omega_m / a
               + Omega_k
               + p.Omega_Lambda * a * a;
    double lhs = (v / p.H0) * (v / p.H0);
    double escala = std::max(1.0, std::fabs(rhs));
    return std::fabs(lhs - rhs) / escala;
}

void simular_modelo(const CosmoParams& params, std::ofstream& file, double t_max, double dt) {
    double a = params.a_init;
    double t = 0.0;

    std::cout << "Simulando: " << params.name << "... ";

    double Omega_k = 1.0 - (params.Omega_r + params.Omega_m + params.Omega_Lambda);
    double rhs = params.Omega_r / (a * a)
               + params.Omega_m / a
               + Omega_k
               + params.Omega_Lambda * a * a;

    if (rhs < 0.0) {
        std::cout << "[ERROR] Imposible iniciar con este tamaño.\n";
        return;
    }

    double v = params.H0 * std::sqrt(rhs);
    double t_guardado = -dt;

    while (t <= t_max && a > 1e-5 && a <= 10.0) {
        if (t - t_guardado >= dt - 1e-12) {
            double H = v / a;
            double eps = friedmann_residual(a, v, params);
            file << std::setprecision(10)
                 << t << "," << a << "," << v << "," << H << ","
                 << eps << "," << params.name << "\n";
            t_guardado = t;
        }

        double acc = get_accel(a, params);
        double h = dt;
        // Factor 0.005 mejora la precision de RK4 en ~256x frente a 0.02
        if (std::fabs(v) > 1e-9) {
            h = std::min(h, 0.005 * a / std::fabs(v));
        }
        if (std::fabs(acc) > 1e-9) {
            h = std::min(h, 0.005 * std::sqrt(a / std::fabs(acc)));
        }
        h = std::max(h, 1e-12);

        // RK4 sobre (a, v)
        double k1_a = v;
        double k1_v = acc;

        double a2 = a + 0.5 * h * k1_a;
        double v2 = v + 0.5 * h * k1_v;
        if (a2 <= 1e-6) break;
        double k2_a = v2;
        double k2_v = get_accel(a2, params);

        double a3 = a + 0.5 * h * k2_a;
        double v3 = v + 0.5 * h * k2_v;
        if (a3 <= 1e-6) break;
        double k3_a = v3;
        double k3_v = get_accel(a3, params);

        double a4 = a + h * k3_a;
        double v4 = v + h * k3_v;
        if (a4 <= 1e-6) break;
        double k4_a = v4;
        double k4_v = get_accel(a4, params);

        a += (h / 6.0) * (k1_a + 2.0 * k2_a + 2.0 * k3_a + k4_a);
        v += (h / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v);
        t += h;
    }

    if (v < 0.0 && a < 1e-3 && t > t_guardado + 1e-12) {
        file << std::setprecision(10)
             << t << ",0.0," << v << ",0.0,0.0," << params.name << "\n";
    }

    std::cout << "Completado.\n";
}

int main() {
    double t_max = 20.0;
    double dt = 0.001;

    std::vector<CosmoParams> modelos = {
        // --- 1. GEOMETRÍA PLANA (Suma = 1.0) ---
        {1.0, 0.0, 0.30, 0.70, 1e-4, "Plano_Nuestro"},
        {1.0, 1.0, 0.00, 0.00, 1e-4, "Plano_Solo_Rad"},
        {1.0, 0.0, 1.00, 0.00, 1e-4, "Plano_Solo_Mat"},
        {1.0, 0.0, 0.00, 1.00, 1e-4, "Plano_Solo_Lambda"},

        // --- 2. GEOMETRÍA CERRADA (Suma = 2.0) ---
        {1.0, 0.0, 0.60, 1.40, 1e-4, "Cerrado_Nuestro"},
        {1.0, 2.0, 0.00, 0.00, 1e-4, "Cerrado_Solo_Rad"},
        {1.0, 0.0, 2.00, 0.00, 1e-4, "Cerrado_Solo_Mat"},
        {1.0, 0.0, 0.00, 2.00, 0.71, "Cerrado_Solo_Lambda"},

        // --- 3. GEOMETRÍA ABIERTA (Suma = 0.5) ---
        {1.0, 0.0, 0.15, 0.35, 1e-4, "Abierto_Nuestro"},
        {1.0, 0.5, 0.00, 0.00, 1e-4, "Abierto_Solo_Rad"},
        {1.0, 0.0, 0.50, 0.00, 1e-4, "Abierto_Solo_Mat"},
        {1.0, 0.0, 0.00, 0.50, 1e-4, "Abierto_Solo_Lambda"}
    };

    std::ofstream file("geometrias_12_modelos.csv");
    if (!file.is_open()) {
        std::cerr << "Error al crear el archivo CSV.\n";
        return 1;
    }

    file << "t,a,v,H,eps_friedmann_rel,modelo\n";

    for (const auto& modelo : modelos) {
        simular_modelo(modelo, file, t_max, dt);
    }

    file.close();
    std::cout << "\nArchivo 'geometrias_12_modelos.csv' generado con exito.\n";
    return 0;
}