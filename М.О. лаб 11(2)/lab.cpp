#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
#include <functional>
#include <limits>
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

// oбмеження 
double g1(const Vec2 &x) { return 4.0 - x.x2; }
Vec2 grad_g1(const Vec2 &x) { return {0.0, -1.0}; }

double g2(const Vec2 &x) { return x.x1 + 5.0; }
Vec2 grad_g2(const Vec2 &x) { return {1.0, 0.0}; }

double gc(const Vec2 &x) { return 25.0 - x.x1 * x.x1 - x.x2 * x.x2; }
Vec2 grad_gc(const Vec2 &x) { return {-2.0 * x.x1, -2.0 * x.x2}; }

// лінійний пошук 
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

    if (!isfinite(f_curr) || f_curr >= f_prev) {
        while ((!isfinite(f_curr) || f_curr >= f_prev) && step > 1e-12) {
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
            if (!isfinite(f_next) || f_next >= f_curr || h_next > 1e6) {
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

Vec2 fletcher_reeves(function<double(const Vec2&)> Phi, function<Vec2(const Vec2&)> gradPhi,
                     Vec2 x0, double eps, int &it_out, int &nF_out, int &nG_out) {
    Vec2 x = x0, g = gradPhi(x), d = g * (-1.0);
    nF_out = 0; nG_out = 1;
    for (it_out = 0; it_out < 5000; it_out++) {
        if (norm2(g) <= eps) return x;
        double h = line_search(Phi, x, d, nF_out);
        Vec2 x_new = x + d * h;
        Vec2 g_new = gradPhi(x_new);
        nG_out++;
        double beta = dot(g_new, g_new) / dot(g, g);
        if ((it_out + 1) % 2 == 0) beta = 0.0;
        d = g_new * (-1.0) + d * beta;
        x = x_new; g = g_new;
    }
    return x;
}

Vec2 sphere_lr8(function<double(const Vec2&)> Phi, function<Vec2(const Vec2&)> gradPhi,
                Vec2 x0, double eps, int &it_out, int &nF_out, int &nG_out) {
    Vec2 x = x0; double Fx = Phi(x), h = 1.0;
    nF_out = 1; nG_out = 0;
    for (it_out = 0; it_out < 5000; it_out++) {
        Vec2 g = gradPhi(x); nG_out++;
        double gn = norm2(g);
        if (gn <= eps) return x;
        Vec2 d = g * (-1.0 / gn);
        while (true) {
            Vec2 xb = x + d * h;
            double Fb = Phi(xb); nF_out++;
            if (Fb < Fx) { x = xb; Fx = Fb; break; }
            h /= 2.0;
            if (h < 1e-12) return x;
        }
    }
    return x;
}

struct Con {
    function<double(const Vec2&)> g;
    function<Vec2(const Vec2&)> grad;
    bool is_eq;
};

void run_sumt(const string &title, vector<Con> cons, Vec2 x0,
              double r0 = 1.0, double c = 10.0, double eps_out = 0.01, double eps_in = 0.01) {
    Vec2 x = x0; double r = r0;
    int totF = 0, totG = 0, k_out = 0;
    for (int k = 1; k <= 30; k++) {
        k_out = k;
        auto Phi = [&](const Vec2 &p) {
            double v = F7(p);
            for (auto &cn : cons) {
                double s = cn.is_eq ? cn.g(p) : max(0.0, cn.g(p));
                v += r * s * s;
            }
            return v;
        };
        auto gradPhi = [&](const Vec2 &p) {
            Vec2 v = gradF7(p);
            for (auto &cn : cons) {
                double s = cn.is_eq ? cn.g(p) : max(0.0, cn.g(p));
                if (cn.is_eq || s > 0.0) v = v + cn.grad(p) * (2.0 * r * s);
            }
            return v;
        };
        int it, nf, ng;
        x = fletcher_reeves(Phi, gradPhi, x, eps_in, it, nf, ng);
        totF += nf; totG += ng;
        double P = 0.0;
        for (auto &cn : cons) {
            double s = cn.is_eq ? cn.g(x) : max(0.0, cn.g(x));
            P += s * s;
        }
        if (r * P <= eps_out) break;
        r *= c;
    }
    cout << left << setw(30) << title << " | it=" << setw(2) << k_out
         << " | r=" << fixed << setprecision(0) << setw(6) << r
         << " | NF=" << setw(4) << totF << " | NG=" << setw(3) << totG
         << setprecision(5) << " | x=(" << x.x1 << "; " << x.x2 << ") | F=" << F7(x) << endl;
}

int main() {
#ifdef _WIN32
    SetConsoleCP(CP_UTF8);
    SetConsoleOutputCP(CP_UTF8);
#endif
    Vec2 x0 = {3.0, -3.0};
    cout << "=== 1. МНОЖНИК c ===" << endl;
    for (double c : {2.0, 4.0, 10.0, 100.0})
        run_sumt("c = " + to_string((int)c), {{g1, grad_g1, false}}, x0, 1.0, c);

    cout << "\n=== 2. ВНУТРІШНІЙ eps ===" << endl;
    for (double e : {0.1, 0.01, 0.001})
        run_sumt("eps_in = " + to_string(e).substr(0, 5), {{g1, grad_g1, false}}, x0, 1.0, 10.0, 0.01, e);

    cout << "\n=== 3. РІВНІСТЬ h(x) = 4 - x2 = 0 ===" << endl;
    run_sumt("Рівність 4 - x2 = 0", {{g1, grad_g1, true}}, x0);

    cout << "\n=== 4. ЛОГ-БАР'ЄР (старт (0; 6), mu = 10 -> 0.01) ===" << endl;
    Vec2 xb = {0.0, 6.0}; double mu = 10.0; int bF = 0, bG = 0;
    for (int k = 1; k <= 4; k++) {
        auto PhiB = [&](const Vec2 &p) {
            double gv = g1(p);
            if (gv >= 0.0) return numeric_limits<double>::infinity();
            return F7(p) - mu * log(-gv);
        };
        auto gradPhiB = [&](const Vec2 &p) {
            return gradF7(p) - grad_g1(p) * (mu / g1(p));
        };
        int it, nf, ng;
        xb = fletcher_reeves(PhiB, gradPhiB, xb, 0.01, it, nf, ng);
        bF += nf; bG += ng;
        cout << fixed << setprecision(5) << "mu=" << setw(5) << mu
             << " | x=(" << xb.x1 << "; " << xb.x2 << ") | g=" << g1(xb)
             << " | F=" << F7(xb) << " | lam=" << mu / (-g1(xb)) << " | NF=" << nf << endl;
        mu /= 10.0;
    }
    cout << "Разом бар'єр: NF=" << bF << ", NG=" << bG << endl;

    cout << "\n=== 5. ДВА ОБМЕЖЕННЯ (x2 >= 4, x1 <= -5) ===" << endl;
    run_sumt("Два обмеження", {{g1, grad_g1, false}, {g2, grad_g2, false}}, x0);

    cout << "\n=== 6. КОЛО (x1^2 + x2^2 >= 25) ===" << endl;
    run_sumt("Коло, старт (3; -3)", {{gc, grad_gc, false}}, {3.0, -3.0});
    run_sumt("Коло, старт (-4; 4)", {{gc, grad_gc, false}}, {-4.0, 4.0});

    cout << "\n=== 7. ВНУТРІШНІЙ МЕТОД ПРИ r = 100 ===" << endl;
    auto Phi100 = [&](const Vec2 &p) { double s = max(0.0, g1(p)); return F7(p) + 100.0 * s * s; };
    auto grad100 = [&](const Vec2 &p) { double s = max(0.0, g1(p)); return gradF7(p) + grad_g1(p) * (200.0 * s); };
    int it1, nf1, ng1, it2, nf2, ng2;
    sphere_lr8(Phi100, grad100, x0, 0.01, it1, nf1, ng1);
    fletcher_reeves(Phi100, grad100, x0, 0.01, it2, nf2, ng2);
    cout << "Сферична (ЛР 8): it=" << it1 << ", NF=" << nf1 << ", NG=" << ng1 << endl;
    cout << "Флетчер-Рівс:    it=" << it2 << ", NF=" << nf2 << ", NG=" << ng2 << endl;
    return 0;
}