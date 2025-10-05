#include <iostream>
#include <iomanip>
#include <cmath>
#include <limits>

using namespace std;

double f(double x) { return x * x * x - 6 * x * x + 5 * x + 12; }
double fp(double x) { return 3 * x * x - 12 * x + 5; }

struct CaseCfg { const char* name; double a, b, x0; };

double readPositiveDouble(const char* prompt, double defaultVal) {
    while (true) {
        cout << prompt;
        double v;
        if (cin >> v) {
            if (v > 0.0) return v;
            cout << "Invalid value (<= 0). Please enter a positive number.\n";
        }
        else {
            cout << "Invalid input. Please enter a number.\n";
            cin.clear();
        }
        cin.ignore(numeric_limits<streamsize>::max(), '\n');
        cout << "Press Enter to use default (" << defaultVal << ") or type a new value.\n";
        cin.clear();
        if (cin.peek() == '\n') { cin.get(); }
        if (cin.peek() == '\n') { cin.get(); return defaultVal; }
    }
}

int readMenuChoice() {
    while (true) {
        cout << "\nChoose option:\n"
            "  1) Root near 3  ( [2.9, 3.1], x0=2.98 )\n"
            "  2) Root near 4  ( [3.9, 4.1], x0=3.97 )\n"
            "  3) Root near -1 ( [-1.2,-0.8], x0=-1.06 )\n"
            "  4) Run ALL three cases\n"
            "Enter 1..4: ";
        int c;
        if (cin >> c) {
            if (c >= 1 && c <= 4) return c;
            cout << "Please enter 1, 2, 3, or 4.\n";
        }
        else {
            cout << "Invalid input. Please enter an integer 1..4.\n";
            cin.clear();
        }
        cin.ignore(numeric_limits<streamsize>::max(), '\n');
    }
}

void run_case(const CaseCfg& C, double eps) {
    double fpa = fabs(fp(C.a));
    double fpb = fabs(fp(C.b));
    double m1 = (fpa < fpb ? fpa : fpb);
    double M1 = (fpa > fpb ? fpa : fpb);

    double fpm = fp(0.5 * (C.a + C.b));
    double sign_fp = (fpm > 0.0 ? 1.0 : -1.0);

    double tau = -2.0 / ((M1 + m1) * sign_fp);
    double q = (M1 - m1) / (M1 + m1);

    double delta = ((C.x0 - C.a) < (C.b - C.x0) ? (C.x0 - C.a) : (C.b - C.x0));
    double phi_x0_minus_x0 = fabs(tau * f(C.x0));     
    bool cond1 = (q < 1.0);
    bool cond2 = (phi_x0_minus_x0 <= (1.0 - q) * delta);

    double h = (q < 0.5) ? ((1.0 - q) / q) * eps : eps;

    long long n_apr = 1;
    if (q > 0.0 && q < 1.0 && phi_x0_minus_x0 > 0.0) {
        double num = log(phi_x0_minus_x0 / ((1.0 - q) * eps));
        double den = log(1.0 / q);
        if (num > 0.0) n_apr = static_cast<long long>(floor(num / den)) + 1;
    }

    cout << "\n " << C.name << " \n";
    cout << "[a,b]=[" << C.a << "," << C.b << "], x0=" << C.x0 << ", eps=" << eps << "\n";
    cout << "|f'(a)|=" << fpa << ", |f'(b)|=" << fpb << ", m1=" << m1 << ", M1=" << M1 << "\n";
    cout << "tau=" << tau << ", q=" << q << ", delta=" << delta << ", |phi(x0)-x0|=" << phi_x0_minus_x0 << "\n";
    cout << "Convergence cond. 1 (max|phi'|<=q<1): " << (cond1 ? "OK" : "FAIL")
        << ", cond. 2 (|phi(x0)-x0|<=(1-q)delta): " << (cond2 ? "OK" : "FAIL") << "\n";
    cout << "A priori steps n=" << n_apr << ", stop threshold h=" << h << "\n";

    cout << left << setw(6) << "k" << setw(20) << "x_k" << setw(20) << "f(x_k)" << setw(20) << "|dx|\n";
    cout << string(66, '-') << "\n";

    int k = 0;
    double x_prev = C.x0;
    cout << left << setw(6) << k << setw(20) << x_prev << setw(20) << f(x_prev) << setw(20) << "-" << "\n";

    const int maxit = 50000;      
    const int show_first = 25;   
    const int show_step = 50;     

    double x_curr = x_prev, dx = 0.0;
    int last_printed_k = 0;

    for (k = 1; k <= maxit; ++k) {
        x_curr = x_prev + tau * f(x_prev);   
        dx = fabs(x_curr - x_prev);

        bool should_print = (k <= show_first) || (k % show_step == 0);
        if (should_print) {
            cout << left << setw(6) << k << setw(20) << x_curr << setw(20) << f(x_curr) << setw(20) << dx << "\n";
            last_printed_k = k;
        }

        if (dx <= h) {
            if (k != last_printed_k) { 
                cout << left << setw(6) << k << setw(20) << x_curr << setw(20) << f(x_curr) << setw(20) << dx << "\n";
            }
            break;
        }
        x_prev = x_curr;
    }

    if (k > maxit) {
        cout << "WARNING: reached max iterations (" << maxit << ") without meeting the stop criterion.\n";
    }

    cout << "Approx. root = " << x_curr << ", f(root)=" << f(x_curr)
        << ", a posteriori iterations = " << k << "\n";
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    cout.setf(std::ios::fixed);
    cout << setprecision(9);

   
    double eps_default = 1e-3;
    double eps = readPositiveDouble("Enter tolerance epsilon (default 1e-3): ", eps_default);

    
    int choice = readMenuChoice();

    CaseCfg C1 = { "Root near 3",   2.9,  3.1,  2.98 };
    CaseCfg C2 = { "Root near 4",   3.9,  4.1,  3.97 };
    CaseCfg C3 = { "Root near -1", -1.2, -0.8, -1.06 };

    switch (choice) {
    case 1: run_case(C1, eps); break;
    case 2: run_case(C2, eps); break;
    case 3: run_case(C3, eps); break;
    case 4: run_case(C1, eps); run_case(C2, eps); run_case(C3, eps); break;
    }

    return 0;
}
