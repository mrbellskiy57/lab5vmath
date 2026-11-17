#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace std;

double f(double x)
{
    return x * x * x - sin(x);
}

double df(double x)
{
    return 3 * x * x - cos(x);
}

struct Interval {
    double a;
    double b;
    double x0;
    double m;  // нижняя граница |f'(x)| на отрезке
};

struct Result {
    double x;
    double modF;
    double error;
    int steps;
    int dfCount;
};

Result solve(const Interval& interval, double eps, bool modified)
{
    if (!isfinite(eps) || eps <= 0 ||
        !isfinite(interval.m) || interval.m <= 0) {
        throw runtime_error("Check eps and m: they must be positive and finite.");
    }

    double x = interval.x0;
    double d = 0;
    int dfCount = 0;

    for (int steps = 0; steps <= 100; ++steps) {
        if (!(interval.a <= x && x <= interval.b)) {
            throw runtime_error("x is outside the interval.");
        }

        const double fx = f(x);
        const double modF = abs(fx);
        const double error = modF / interval.m;

        if (error <= eps) {
            return { x, modF, error, steps, dfCount };
        }

        if (steps == 100) {
            break;
        }

		// один раз вычисляем производную для мод ньютона, затем используем её на всех последующих итерациях
        if (steps == 0 || !modified) {
            d = df(x);
            ++dfCount;

            if (d == 0 || !isfinite(d)) {
                throw runtime_error("The derivative is zero or undefined.");
            }
        }

        x = x - fx / d;
    }

    throw runtime_error("The requested precision was not reached in 100 steps.");
}

int main()
{
    const double eps = 1e-6;
    const double m = df(0.8);

    const Interval intervals[] = {
        {-1.0, -0.8, -1.0, m},
        {-0.1,  0.1,  0.1, -df(0.1)},
        { 0.8,  1.0,  1.0, m}
    };

    try {
        cout << "x^3 = sin(x)\nModified Newton, eps = " << eps << '\n';

        for (const Interval& interval : intervals) {
            const Result result = solve(interval, eps, true);

            cout << setprecision(16)
                << '[' << interval.a << ", " << interval.b << "]"
                << "  x = " << result.x
                << "  |f(x)| = " << setprecision(4) << result.modF
                << "  |f(x)|/m = " << result.error
                << "  steps = " << result.steps << '\n';
        }

        // сравниваем методы на положительном корне
        const Interval& positive = intervals[2];

        cout << "\nPositive root: number of steps\n"
            << "eps         modified    ordinary\n";

        for (int power = 2; power <= 9; ++power) {
            const double testEps = pow(10.0, -power);
            const Result modified = solve(positive, testEps, true);
            const Result ordinary = solve(positive, testEps, false);

            cout << left << setw(12) << testEps
                << setw(12) << modified.steps
                << ordinary.steps << '\n';
        }

        const Result modified = solve(positive, eps, true);
        const Result ordinary = solve(positive, eps, false);

        cout << "\nPositive root at eps = " << eps << '\n'
            << "Method      Steps       f'(x) calls  |f(x)|/m\n"
            << "Modified    " << setw(12) << modified.steps
            << setw(13) << modified.dfCount << modified.error << '\n'
            << "Ordinary    " << setw(12) << ordinary.steps
            << setw(13) << ordinary.dfCount << ordinary.error << '\n';
    }
    catch (const exception& e) {
        cerr << e.what() << '\n';
        return 1;
    }
}