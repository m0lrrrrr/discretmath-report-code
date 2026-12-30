#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <stdexcept>

using namespace std;

using V = vector<double>;
using M = vector<V>;

M eye(int n) {
    M a(n, V(n));
    for (int i = 0; i < n; i++)
        a[i][i] = 1;
    return a;
}

void print(const V& v) {
    for (double x : v)
        cout << setw(14) << x;
    cout << '\n';
}

void print(const M& a) {
    for (auto& r : a)
        print(r);
}

struct LUP {
    M P, L, U;
};

LUP lup(M U, bool pivot = true) {
    int n = U.size();
    M L = eye(n), P = eye(n);

    for (int k = 0; k < n; k++) {
        int p = k;

        if (pivot)
            for (int i = k + 1; i < n; i++)
                if (abs(U[i][k]) > abs(U[p][k]))
                    p = i;

        if (abs(U[p][k]) < 1e-12)
            throw runtime_error("Zero pivot");

        swap(U[k], U[p]);
        swap(P[k], P[p]);

        for (int j = 0; j < k; j++)
            swap(L[k][j], L[p][j]);

        for (int i = k + 1; i < n; i++) {
            L[i][k] = U[i][k] / U[k][k];

            for (int j = k; j < n; j++)
                U[i][j] -= L[i][k] * U[k][j];
        }
    }

    return {P, L, U};
}

V forward(const M& L, const V& b) {
    V z(b.size());

    for (int i = 0; i < (int)b.size(); i++) {
        double s = b[i];

        for (int j = 0; j < i; j++)
            s -= L[i][j] * z[j];

        z[i] = s / L[i][i];
    }

    return z;
}

V backward(const M& U, const V& z) {
    V x(z.size());

    for (int i = (int)z.size() - 1; i >= 0; i--) {
        double s = z[i];

        for (int j = i + 1; j < (int)z.size(); j++)
            s -= U[i][j] * x[j];

        x[i] = s / U[i][i];
    }

    return x;
}

V mul(const M& A, const V& b) {
    V x(A.size());

    for (int i = 0; i < (int)A.size(); i++)
        for (int j = 0; j < (int)b.size(); j++)
            x[i] += A[i][j] * b[j];
    return x;
}

V solve(const M& A, const V& b) {
    auto t = lup(A);

    return backward(t.U, forward(t.L, mul(t.P, b)));
}

V tri(const V& a, V d, const V& c, V b) {
    int n = d.size();

    for (int i = 1; i < n; i++) {
        double q = a[i - 1] / d[i - 1];

        d[i] -= q * c[i - 1];
        b[i] -= q * b[i - 1];
    }

    V x(n);

    x[n - 1] = b[n - 1] / d[n - 1];

    for (int i = n - 2; i >= 0; i--)
        x[i] = (b[i] - c[i] * x[i + 1]) / d[i];

    return x;
}

M spline(const V& x, const V& y) {
    int n = x.size();

    V h(n - 1), s(n - 1), v(n - 1), d(n), b(n);

    for (int i = 0; i < n - 1; i++) {
        h[i] = x[i + 1] - x[i];
        s[i] = (y[i + 1] - y[i]) / h[i];
        v[i] = 1 / h[i];
    }

    for (int i = 0; i < n; i++) {
        if (i > 0) {
            d[i] += 2 * v[i - 1];
            b[i] += 3 * s[i - 1] * v[i - 1];
        }

        if (i < n - 1) {
            d[i] += 2 * v[i];
            b[i] += 3 * s[i] * v[i];
        }
    }

    V D = tri(v, d, v, b);
    M out;

    for (int i = 0; i < n - 1; i++)
        out.push_back({
            y[i],
            D[i],
            (3 * s[i] - 2 * D[i] - D[i + 1]) / h[i],
            (D[i] + D[i + 1] - 2 * s[i]) / (h[i] * h[i])
        });

    return out;
}

double cond(M A) {
    int n = A.size();

    for (int k = 0; k < 10000; k++) {
        int p = 0, q = 1;
        double m = 0;

        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
                if (abs(A[i][j]) > m) {
                    m = abs(A[i][j]);
                    p = i;
                    q = j;
                }

        if (m < 1e-10)
            break;

        double t = 0.5 * atan2(
            2 * A[p][q],
            A[q][q] - A[p][p]
        );

        double c = cos(t), s = sin(t);
        double u = A[p][p];
        double v = A[q][q];
        double w = A[p][q];

        for (int i = 0; i < n; i++) {
            if (i != p && i != q) {
                double a = A[i][p];
                double b = A[i][q];

                A[i][p] = A[p][i] = c * a - s * b;
                A[i][q] = A[q][i] = s * a + c * b;
            }
        }

        A[p][p] = c * c * u - 2 * s * c * w + s * s * v;
        A[q][q] = s * s * u + 2 * s * c * w + c * c * v;
        A[p][q] = A[q][p] = 0;
    }

    double lo = 1e300, hi = 0;

    for (int i = 0; i < n; i++) {
        lo = min(lo, abs(A[i][i]));
        hi = max(hi, abs(A[i][i]));
    }

    return hi / lo;
}

int main() {
    cout << fixed << setprecision(4);

    cout << "28.1-1\n";

    print(forward(
        {{1, 0, 0}, {4, 1, 0}, {-6, 5, 1}},
        {3, 14, -7}
    ));

    cout << "28.1-2\n";

    auto t = lup(
        {{4, -5, 6}, {8, -6, 7}, {12, -7, 12}},
        false
    );

    print(t.L);
    print(t.U);

    cout << "28.1-3\n";

    M A = {
        {1, 5, 4},
        {2, 0, 3},
        {5, 8, 2}
    };

    t = lup(A);

    print(t.P);
    print(t.L);
    print(t.U);

    print(solve(A, {12, 9, 5}));

    cout << "28-1\n";

    V a(4, -1);
    V d = {1, 2, 2, 2, 2};

    print(tri(a, d, a, V(5, 1)));

    M inv(5, V(5));

    for (int j = 0; j < 5; j++) {
        V e(5);
        e[j] = 1;

        V x = tri(a, d, a, e);

        for (int i = 0; i < 5; i++)
            inv[i][j] = x[i];
    }

    print(inv);

    cout << "28-2: illustrative spline example\n";

    print(spline({0, 1, 2}, {0, 1, 0}));

    M data = {
        {1.3, 4, 9.0, 186},
        {1.4, 4, 9.0, 185},
        {1.5, 4, 10.1, 208},
        {1.5, 4, 9.6, 202},
        {1.7, 4, 9.6, 199},
        {1.9, 4, 10.2, 211},
        {2.0, 4, 10.2, 215},
        {2.0, 4, 10.8, 221},
        {2.1, 4, 11.1, 225},
        {2.1, 4, 11.2, 231},
        {2.1, 4, 11.2, 227},
        {2.2, 4, 11.4, 231},
        {2.3, 4, 11.2, 234},
        {2.7, 4, 11.7, 238},
        {2.7, 6, 12.7, 252},
        {2.7, 4, 12.4, 253},
        {2.7, 4, 11.9, 242},
        {3.0, 6, 13.6, 277},
        {3.1, 6, 14.5, 296},
        {3.4, 6, 14.2, 290},
        {3.4, 6, 14.9, 303},
        {3.5, 6, 14.8, 294},
        {3.8, 8, 16.1, 326},
        {3.8, 8, 16.5, 341},
        {4.2, 8, 17.6, 357},
        {4.2, 6, 16.3, 325},
        {4.2, 8, 17.9, 359},
        {4.2, 8, 17.4, 350},
        {4.3, 8, 18.8, 379},
        {4.6, 8, 17.6, 358},
        {4.7, 8, 18.0, 364},
        {4.9, 8, 18.5, 376},
        {5.1, 8, 18.3, 375},
        {5.2, 8, 19.5, 394},
        {5.4, 8, 19.8, 399},
        {5.5, 8, 19.6, 396},
        {5.9, 8, 20.1, 410},
        {6.0, 8, 19.9, 405},
        {6.0, 8, 20.2, 413},
        {6.0, 8, 20.8, 417}
    };

    for (int n : {6, 7}) {
        M X;
        V y;

        for (auto r : data) {
            V row;

            if (n == 7)
                row.push_back(1);

            for (int j = 0; j < 3; j++)
                row.push_back(r[j]);

            for (int j = 0; j < 3; j++)
                row.push_back(r[j] * r[j]);

            X.push_back(row);
            y.push_back(r[3]);
        }

        M G(n, V(n));
        V b(n);

        for (int k = 0; k < (int)y.size(); k++) {
            for (int i = 0; i < n; i++) {
                b[i] += X[k][i] * y[k];

                for (int j = 0; j < n; j++)
                    G[i][j] += X[k][i] * X[k][j];
            }
        }

        cout << "Model: " << n << " coefficients\n";
        cout << "Gram matrix:\n";

        print(G);

        cout << "b:\n";

        print(b);

        auto z = lup(G);

        cout << "P,L,U:\n";

        print(z.P);
        print(z.L);
        print(z.U);

        for (double lam : {0.0, 0.5, 5.0}) {
            M B = G;

            for (int i = 0; i < n; i++)
                B[i][i] += lam;

            V w = solve(B, b);
            V pred = mul(X, w);

            double err = 0, norm = 0;

            for (double v : w)
                norm += v * v;

            for (int i = 0; i < (int)y.size(); i++)
                err += pow(y[i] - pred[i], 2);

            cout << "lambda=" << lam
                 << " RMSE=" << sqrt(err / y.size())
                 << " condition=" << cond(B)
                 << " norm=" << sqrt(norm)
                 << "\nw:\n";

            print(w);

            if (lam == 0) {
                cout << "ID, y, prediction, residual\n";

                for (int i = 0; i < (int)y.size(); i++)
                    print(V{
                        double(i + 1),
                        y[i],
                        pred[i],
                        y[i] - pred[i]
                    });
            }
        }
    }

    return 0;
}