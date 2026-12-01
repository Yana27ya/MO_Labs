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
    Vec2 operator+(const Vec2 &o) const { return {x1 + o.x1, x2 + o.x2}; }
    Vec2 operator-(const Vec2 &o) const { return {x1 - o.x1, x2 - o.x2}; }
    Vec2 operator*(double s) const { return {x1 * s, x2 * s}; }
};

double dot(const Vec2 &a, const Vec2 &b) { return a.x1 * b.x1 + a.x2 * b.x2; }
double norm2(const Vec2 &a) { return sqrt(dot(a, a)); }

double F7(const Vec2 &x) {
    return 3.0 * x.x1 * x.x1 + x.x2 * x.x2 + 2.0 * x.x1 * x.x2 + 16.0 * x.x1 + 4.0 * x.x2;
}
Vec2 gradF7(const Vec2 &x) {
    return {6.0 * x.x1 + 2.0 * x.x2 + 16.0, 2.0 * x.x1 + 2.0 * x.x2 + 4.0};
}

// Обмеження 1
double g_con(const Vec2 &x) { return 4.0 - x.x2; }
Vec2 grad_g(const Vec2 &x)  { return {0.0, -1.0}; }

// Лінійний пошук 
double line_search(function<double(const Vec2&)> Phi, const Vec2 &x, const Vec2 &d,
                   int &nF_count, double delta0 = 0.01, double eps = 1e-6) {
    auto phi = [&](double h) {
        nF_count++;
        return Phi({x.x1 + h * d.x1, x.x2 + h * d.x2});
    };

    double h_prev = 0.0, f_prev = phi(0.0);
    double step = delta0;
    double h_curr = step, f_curr = phi(h_curr);
    double a = 0.0, b = 0.0;

    if (f_curr >= f_prev) {
        while (f_curr >= f_prev && step > 1e-12) {
            step /= 2.0;
            h_curr = step;
            f_curr = phi(h_curr);
        }
        a = 0.0; b = h_curr * 2.0;
    } else {
        while (true) {
            step *= 2.0;
            double h_next = h_curr + step;
            double f_next = phi(h_next);
            if (f_next >= f_curr || h_next > 1e6) {
                a = h_prev; b = h_next;
                break;
            }
            h_prev = h_curr; f_prev = f_curr;
            h_curr = h_next; f_curr = f_next;
        }
    }

    const double tau = (sqrt(5.0) - 1.0) / 2.0;
    double x1 = b - tau * (b - a), x2 = a + tau * (b - a);
    double f1 = phi(x1), f2 = phi(x2);

    while ((b - a) > eps) {
        if (f1 < f2) {
            b = x2; x2 = x1; f2 = f1;
            x1 = b - tau * (b - a); f1 = phi(x1);
        } else {
            a = x1; x1 = x2; f1 = f2;
            x2 = a + tau * (b - a); f2 = phi(x2);
        }
    }
    return 0.5 * (a + b);
}

// Внутрішній метод
Vec2 fletcher_reeves(function<double(const Vec2&)> Phi, function<Vec2(const Vec2&)> gradPhi,
                     Vec2 x0, double eps, int &it_out, int &nF_out, int &nG_out,
                     bool verbose = false, int max_iter = 5000) {
    Vec2 x = x0;
    Vec2 g = gradPhi(x);
    Vec2 d = g * (-1.0);
    nF_out = 0; nG_out = 1;

    if (verbose) {
        cout << "  --- Внутрішній протокол Флетчера-Рівса (r = 1) ---" << endl;
    }

    for (it_out = 0; it_out < max_iter; it_out++) {
        double gn = norm2(g);
        if (gn <= eps) {
            if (verbose) {
                cout << fixed << setprecision(6)
                     << "  k=" << it_out << " | x=(" << x.x1 << "; " << x.x2 << ") | Phi=" << Phi(x)
                     << " | ||g||=" << scientific << setprecision(2) << gn << " -> СТОП" << endl;
            }
            return x;
        }
        double h = line_search(Phi, x, d, nF_out, 0.01, 1e-6);
        Vec2 x_new = x + d * h;
        Vec2 g_new = gradPhi(x_new);
        nG_out++;

        double beta = dot(g_new, g_new) / dot(g, g);
        if ((it_out + 1) % 2 == 0) beta = 0.0;

        if (verbose) {
            cout << fixed << setprecision(6)
                 << "  k=" << it_out << " | x=(" << x.x1 << "; " << x.x2 << ") | Phi=" << Phi(x)
                 << " | ||g||=" << gn << " | h=" << h << " | beta=" << beta << endl;
        }
        d = g_new * (-1.0) + d * beta;
        x = x_new; g = g_new;
    }
    return x;
}

int main() {
#ifdef _WIN32
    SetConsoleCP(CP_UTF8);
    SetConsoleOutputCP(CP_UTF8);
#endif

    Vec2 x = {3.0, -3.0};
    double r = 1.0, c = 10.0, eps = 0.01;
    int tot_nF = 0, tot_nG = 0;

    cout << "=== ПРОТОКОЛ ЗОВНІШНІХ ІТЕРАЦІЙ (Варіант 7: x2 >= 4) ===" << endl;
    cout << left << setw(3) << "k" << setw(7) << "r" << setw(21) << "x(r)"
         << setw(11) << "F(x(r))" << setw(10) << "g(x(r))" << setw(10) << "r*P"
         << setw(8) << "2r*g" << setw(5) << "it" << setw(6) << "NPhi" << "NPhi_tot" << endl;
    cout << string(92, '-') << endl;

    for (int k = 1; k <= 10; k++) {
        auto Phi = [&](const Vec2 &p) {
            double s = max(0.0, g_con(p));
            return F7(p) + r * s * s;
        };
        auto gradPhi = [&](const Vec2 &p) {
            double s = max(0.0, g_con(p));
            return gradF7(p) + grad_g(p) * (2.0 * r * s);
        };

        int it_fr = 0, nf = 0, ng = 0;
        x = fletcher_reeves(Phi, gradPhi, x, eps, it_fr, nf, ng, (k == 1));
        tot_nF += nf; tot_nG += ng;

        double gx = g_con(x);
        double s = max(0.0, gx);
        double rP = r * s * s;
        double lam = 2.0 * r * s;

        cout << left << setw(3) << k << fixed << setprecision(0) << setw(7) << r
             << setprecision(5) << "(" << setw(8) << x.x1 << ";" << setw(8) << x.x2 << ")  "
             << setw(11) << F7(x) << setprecision(6) << setw(10) << gx
             << setw(10) << rP << setprecision(4) << setw(8) << lam
             << setw(5) << it_fr << setw(6) << nf << tot_nF << endl;

        if (rP <= eps) break;
        r *= c;
    }

    cout << string(92, '-') << endl;
    cout << "Всього: N_Phi = " << tot_nF << ", N_gradPhi = " << tot_nG << endl;

    // Пункт 6: Дошліфовування проєкцією на межу x2 = 4
    Vec2 x_hat = {x.x1, 4.0};
    cout << fixed << setprecision(6)
         << "\nДошліфовування проєкцією на x2 = 4: x_hat = (" << x_hat.x1 << "; " << x_hat.x2
         << "), g = " << g_con(x_hat) << ", F = " << F7(x_hat) << endl;

    // Порівняння
    double r_big = 1e6;
    auto Phi_big = [&](const Vec2 &p) {
        double s = max(0.0, g_con(p));
        return F7(p) + r_big * s * s;
    };
    auto gradPhi_big = [&](const Vec2 &p) {
        double s = max(0.0, g_con(p));
        return gradF7(p) + grad_g(p) * (2.0 * r_big * s);
    };
    int it_b = 0, nf_b = 0, ng_b = 0;
    Vec2 x_big = fletcher_reeves(Phi_big, gradPhi_big, {3.0, -3.0}, eps, it_b, nf_b, ng_b, false);
    cout << "Одразу r = 10^6 зі старту (3; -3): it = " << it_b << ", N_Phi = " << nf_b
         << ", N_grad = " << ng_b << ", x = (" << x_big.x1 << "; " << x_big.x2 << "), F = " << F7(x_big) << endl;

    return 0;
}