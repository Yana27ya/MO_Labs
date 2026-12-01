#include <iostream>
#include <iomanip>
#include <cmath>
#include <string>
#include <functional>
#ifdef _WIN32
#include <windows.h>
#endif

using namespace std;

struct Vec2 {
    double x1, x2;
};

int g_nF = 0; 


double F7(const Vec2 &x) {
    g_nF++;
    return 3.0 * x.x1 * x.x1 + x.x2 * x.x2 + 2.0 * x.x1 * x.x2 + 16.0 * x.x1 + 4.0 * x.x2;
}

double G_nonsmooth(const Vec2 &x) {
    g_nF++;
    return 2.0 * abs(x.x1 - 1.0) + 3.0 * abs(x.x2 + 2.0) + 0.5 * pow(x.x1 - 1.0, 2);
}

// функція Розенброка
double F_ros(const Vec2 &x) {
    g_nF++;
    double t1 = 1.0 - x.x1;
    double t2 = x.x2 - x.x1 * x.x1;
    return t1 * t1 + 100.0 * t2 * t2;
}

// функція 1: Дослідний пошук
Vec2 explore(function<double(const Vec2&)> F, Vec2 y, double Fy, double d, double &Fz) {
    Vec2 z = y;
    Fz = Fy;

    // координата x1
    Vec2 t = {z.x1 + d, z.x2};
    double Ft = F(t);
    if (Ft < Fz) {
        z = t; Fz = Ft;
    } else {
        t = {z.x1 - d, z.x2};
        Ft = F(t);
        if (Ft < Fz) { z = t; Fz = Ft; }
    }

    // координата x2 
    t = {z.x1, z.x2 + d};
    Ft = F(t);
    if (Ft < Fz) {
        z = t; Fz = Ft;
    } else {
        t = {z.x1, z.x2 - d};
        Ft = F(t);
        if (Ft < Fz) { z = t; Fz = Ft; }
    }
    return z;
}

// функція 2: Пошук за зразком
Vec2 pattern_move(const Vec2 &z, const Vec2 &base) {
    return {z.x1 + (z.x1 - base.x1), z.x2 + (z.x2 - base.x2)};
}

struct HJResult {
    Vec2 x;
    double Fx;
    int bases;
    int nF;
};

HJResult hooke_jeeves(function<double(const Vec2&)> F, Vec2 x0, double d0, double eps, bool verbose = false) {
    g_nF = 0;
    Vec2 base = x0;
    double Fb = F(base);
    Vec2 y = base;
    double Fy = Fb;
    double d = d0;
    bool from_pattern = false;
    int k = 0;

    if (verbose) {
        cout << left << setw(3) << "k" << setw(22) << "дія" << setw(20) << "звідки"
             << setw(11) << "F" << setw(9) << "Delta" << setw(20) << "куди"
             << setw(11) << "F_new" << "N_F" << endl;
        cout << string(102, '-') << endl;
    }

    while (true) {
        double Fz = 0.0;
        Vec2 z = explore(F, y, Fy, d, Fz);
        if (verbose) {
            string act = from_pattern ? "дослідний із зразка" : "дослідний із бази";
            cout << left << setw(3) << k << setw(22) << act << fixed << setprecision(4)
                 << "(" << setw(7) << y.x1 << ";" << setw(7) << y.x2 << ")  "
                 << setw(11) << Fy << setw(9) << d
                 << "(" << setw(7) << z.x1 << ";" << setw(7) << z.x2 << ")  "
                 << setw(11) << Fz << g_nF << endl;
        }

        if (Fz < Fb) {
            y = pattern_move(z, base);
            Fy = F(y);
            k++;
            base = z; Fb = Fz; from_pattern = true;
            if (verbose) {
                cout << left << setw(3) << k << setw(22) << "нова база -> зразок" << fixed << setprecision(4)
                     << "(" << setw(7) << base.x1 << ";" << setw(7) << base.x2 << ")  "
                     << setw(11) << Fb << setw(9) << d
                     << "(" << setw(7) << y.x1 << ";" << setw(7) << y.x2 << ")  "
                     << setw(11) << Fy << g_nF << endl;
            }
        } else if (from_pattern) {
            y = base; Fy = Fb; from_pattern = false;
            if (verbose) {
                cout << left << setw(3) << k << setw(22) << "повернення в базу" << fixed << setprecision(4)
                     << "(" << setw(7) << base.x1 << ";" << setw(7) << base.x2 << ")  "
                     << setw(11) << Fb << setw(9) << d << setw(20) << "-" << setw(11) << "-" << g_nF << endl;
            }
        } else {
            d /= 2.0;
            if (verbose) {
                cout << left << setw(3) << k << setw(22) << "дроблення Delta" << fixed << setprecision(4)
                     << "(" << setw(7) << base.x1 << ";" << setw(7) << base.x2 << ")  "
                     << setw(11) << Fb << setw(9) << d << setw(20) << "-" << setw(11) << "-" << g_nF << endl;
            }
            if (d < eps) {
                return {base, Fb, k, g_nF};
            }
        }
    }
}

int main() {
#ifdef _WIN32
    SetConsoleCP(CP_UTF8);
    SetConsoleOutputCP(CP_UTF8);
#endif

    cout << "=== 1. ПРОТОКОЛ F7 (Delta0 = 1.0, eps = 0.01) ===" << endl;
    HJResult r1 = hooke_jeeves(F7, {3.0, -3.0}, 1.0, 0.01, true);
    double err1 = sqrt(pow(r1.x.x1 + 3.0, 2) + pow(r1.x.x2 - 1.0, 2));
    cout << fixed << setprecision(6) << "Результат: x* = (" << r1.x.x1 << "; " << r1.x.x2
         << "), F = " << r1.Fx << ", баз = " << r1.bases << ", NF = " << r1.nF
         << ", похибка = " << scientific << setprecision(2) << err1 << endl << endl;

    HJResult r2 = hooke_jeeves(F7, {3.0, -3.0}, 0.7, 0.01, false);
    double err2 = sqrt(pow(r2.x.x1 + 3.0, 2) + pow(r2.x.x2 - 1.0, 2));
    cout << "=== 2. F7 (Delta0 = 0.7, eps = 0.01) ===" << endl;
    cout << fixed << setprecision(6) << "x* = (" << r2.x.x1 << "; " << r2.x.x2
         << "), F = " << r2.Fx << ", баз = " << r2.bases << ", NF = " << r2.nF
         << ", похибка = " << scientific << setprecision(2) << err2 << endl << endl;

    HJResult rg = hooke_jeeves(G_nonsmooth, {5.0, -3.0}, 1.0, 0.01, false);
    cout << "=== 3. НЕГЛАДКА ФУНКЦІЯ G (старт (5; -3)) ===" << endl;
    cout << fixed << setprecision(6) << "x* = (" << rg.x.x1 << "; " << rg.x.x2
         << "), G = " << rg.Fx << ", баз = " << rg.bases << ", NF = " << rg.nF << endl << endl;

    HJResult rr1 = hooke_jeeves(F_ros, {-1.2, 1.0}, 1.0, 0.01, false);
    HJResult rr2 = hooke_jeeves(F_ros, {-1.2, 1.0}, 1.0, 1e-4, false);
    cout << "=== 4. РОЗЕНБРОК (старт (-1.2; 1)) ===" << endl;
    cout << fixed << setprecision(5) << "eps = 0.01:  x* = (" << rr1.x.x1 << "; " << rr1.x.x2
         << "), F = " << rr1.Fx << ", баз = " << rr1.bases << ", NF = " << rr1.nF << endl;
    cout << fixed << setprecision(5) << "eps = 1e-4:  x* = (" << rr2.x.x1 << "; " << rr2.x.x2
         << "), F = " << scientific << setprecision(2) << rr2.Fx << ", баз = " << rr2.bases << ", NF = " << rr2.nF << endl;

    return 0;
}