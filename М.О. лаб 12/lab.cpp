#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
#include <limits>
#include <algorithm>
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

struct Wall {
    Vec2 a;
    double b;
    int id;
};

// Лінійний пошук із парканом hmax (Свенн delta0 = 0.01 + золотий переріз 1e-6)
double line_search_fence(const Vec2 &x, const Vec2 &d, double hmax, int &nF_out,
                         double delta0 = 0.01, double eps = 1e-6) {
    auto phi = [&](double h) {
        if (h > hmax) return numeric_limits<double>::infinity();
        nF_out++;
        return F7(x + d * h);
    };

    if (hmax <= 0.0) return 0.0;
    double h_prev = 0.0, f_prev = phi(0.0);
    double step = min(delta0, hmax);
    double h_curr = step, f_curr = phi(h_curr);
    double a = 0.0, b = hmax;

    if (!isfinite(f_curr) || f_curr >= f_prev) {
        while ((!isfinite(f_curr) || f_curr >= f_prev) && step > 1e-12) {
            step /= 2.0;
            h_curr = step;
            f_curr = phi(h_curr);
        }
        a = 0.0; b = min(h_curr * 2.0, hmax);
    } else {
        while (true) {
            if (abs(h_curr - hmax) < 1e-12) { a = h_prev; b = hmax; break; }
            step *= 2.0;
            double h_next = h_curr + step;
            if (h_next >= hmax) {
                h_next = hmax;
                double f_next = phi(h_next);
                a = (f_next < f_curr) ? h_curr : h_prev;
                b = hmax;
                break;
            }
            double f_next = phi(h_next);
            if (f_next >= f_curr) { a = h_prev; b = h_next; break; }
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
    double h_res = 0.5 * (a + b);
    if (isfinite(hmax) && abs(hmax - h_res) < 1e-5 && phi(hmax) <= phi(h_res)) h_res = hmax;
    return h_res;
}

void rosen(const string &title, const vector<Wall> &walls, Vec2 x0, double eps = 0.01) {
    cout << "\n=== " << title << " ===" << endl;
    Vec2 x = x0;
    int nF_tot = 0, nG_tot = 0;

    // Крок 0: проєкція недопустимого старту
    for (int p = 0; p < 10; p++) {
        int worst = -1; double max_g = 1e-9;
        for (int j = 0; j < (int)walls.size(); j++) {
            double g = dot(walls[j].a, x) - walls[j].b;
            if (g > max_g) { max_g = g; worst = j; }
        }
        if (worst == -1) break;
        double a2 = dot(walls[worst].a, walls[worst].a);
        x = x - walls[worst].a * (max_g / a2);
        cout << fixed << setprecision(5) << "Крок 0 (проєкція на стіну " << walls[worst].id
             << "): x = (" << x.x1 << "; " << x.x2 << "), F = " << F7(x) << endl;
    }

    vector<int> I;
    for (int j = 0; j < (int)walls.size(); j++) {
        if (abs(dot(walls[j].a, x) - walls[j].b) < 1e-9) I.push_back(j);
    }

    for (int k = 0; k < 30; k++) {
        Vec2 gr = gradF7(x);
        nG_tot++;

        // Обчислення напрямку d = -P * gradF
        Vec2 d = gr * (-1.0);
        if (I.size() == 1) {
            Vec2 a = walls[I[0]].a;
            double proj = dot(a, gr) / dot(a, a);
            d = (gr - a * proj) * (-1.0);
        } else if (I.size() >= 2) {
            d = {0.0, 0.0}; 
        }

        double dn = norm2(d);
        if (dn <= eps) {
            vector<double> u;
            if (I.size() == 1) {
                Vec2 a = walls[I[0]].a;
                u.push_back(-dot(a, gr) / dot(a, a));
            } else if (I.size() == 2) {
                Vec2 a1 = walls[I[0]].a, a2 = walls[I[1]].a;
                double m11 = dot(a1, a1), m12 = dot(a1, a2), m22 = dot(a2, a2);
                double det = m11 * m22 - m12 * m12;
                double r1 = -dot(a1, gr), r2 = -dot(a2, gr);
                u.push_back((r1 * m22 - r2 * m12) / det);
                u.push_back((m11 * r2 - m12 * r1) / det);
            }

            cout << "k=" << k << " | x=(" << x.x1 << "; " << x.x2 << ") | ||d||=" << scientific << setprecision(2) << dn
                 << " <= eps | u = [";
            cout << fixed << setprecision(4);
            for (size_t i = 0; i < u.size(); i++) cout << u[i] << (i + 1 < u.size() ? "; " : "");
            cout << "]" << endl;

            int min_idx = -1; double min_u = -1e-9;
            for (int i = 0; i < (int)u.size(); i++) {
                if (u[i] < min_u) { min_u = u[i]; min_idx = i; }
            }
            if (min_idx == -1) {
                cout << "-> СТОП (Кун-Таккер): x* = (" << x.x1 << "; " << x.x2 << "), F* = "
                     << F7(x) << ", NF = " << nF_tot << ", N_grad = " << nG_tot << endl;
                return;
            } else {
                cout << "-> Відпускаємо стіну " << walls[I[min_idx]].id << " (u = " << min_u << " < 0)" << endl;
                I.erase(I.begin() + min_idx);
                continue;
            }
        }

        // Паркан hmax
        double hmax = numeric_limits<double>::infinity();
        int jhit = -1;
        for (int j = 0; j < (int)walls.size(); j++) {
            if (find(I.begin(), I.end(), j) != I.end()) continue;
            double ad = dot(walls[j].a, d);
            if (ad > 1e-12) {
                double hj = (walls[j].b - dot(walls[j].a, x)) / ad;
                if (hj < hmax) { hmax = hj; jhit = j; }
            }
        }

        int nf = 0;
        double h = line_search_fence(x, d, hmax, nf);
        nF_tot += nf;
        Vec2 x_new = x + d * h;

        cout << fixed << setprecision(5) << "k=" << k << " | x=(" << x.x1 << "; " << x.x2
             << ") | d=(" << setprecision(3) << d.x1 << "; " << d.x2 << ") | hmax=";
        if (isfinite(hmax)) cout << setprecision(5) << hmax; else cout << "inf";
        cout << " | h=" << setprecision(5) << h << " | x_new=(" << x_new.x1 << "; " << x_new.x2
             << ") | F=" << F7(x_new) << " | nf=" << nf << endl;

        x = x_new;
        if (jhit != -1 && abs(h - hmax) < 1e-6) {
            I.push_back(jhit);
            sort(I.begin(), I.end());
            cout << "-> Уперлися в стіну " << walls[jhit].id << endl;
        }
    }
}

int main() {
#ifdef _WIN32
    SetConsoleCP(CP_UTF8);
    SetConsoleOutputCP(CP_UTF8);
#endif
    Wall w1 = {{0.0, -1.0}, -4.0, 1}; // x2 >= 4
    Wall w2 = {{1.0,  0.0}, -5.0, 2}; // x1 <= -5
    Wall w3 = {{1.0,  0.0}, -1.0, 3}; // x1 <= -1

    rosen("Прогін 1: Стіна 1, старт (3; -3)", {w1}, {3.0, -3.0});
    rosen("Прогін 2: Стіни 1 + 2, старт (3; -3)", {w1, w2}, {3.0, -3.0});
    rosen("Другий старт (-13; 5): Стіна 1", {w1}, {-13.0, 5.0});
    rosen("Другий старт (-13; 5): Стіни 1 + 2", {w1, w2}, {-13.0, 5.0});
    rosen("Прогін 3: Відпускання (Стіни 1 + 3), старт (-1; 4)", {w1, w3}, {-1.0, 4.0});

    cout << "\n=== 8. КОЛО R = 5 (проєкція точки, h = 0.1) ===" << endl;
    Vec2 starts[2] = {{3.0, -3.0}, {-4.0, 4.0}};
    for (auto st : starts) {
        Vec2 x = st;
        for (int k = 1; k <= 200; k++) {
            Vec2 y = x - gradF7(x) * 0.1;
            double ny = norm2(y);
            Vec2 xn = (ny < 5.0) ? y * (5.0 / ny) : y;
            if (norm2(xn - x) <= 0.01) {
                cout << fixed << setprecision(5) << "Старт (" << st.x1 << "; " << st.x2
                     << "): k=" << k << ", x*=(" << xn.x1 << "; " << xn.x2
                     << "), ||x*||=" << norm2(xn) << ", F=" << F7(xn) << endl;
                break;
            }
            x = xn;
        }
    }
    return 0;
}
