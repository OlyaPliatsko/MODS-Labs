using System;
using System.IO;
using System.Numerics;
using ScottPlot;

class Program
{
    const int n = 17;
    const int N = 100 * n;
    const int K = 50;

    static readonly double power = (2.0 * n + 1) / 3.0;

    // Вихідна функція
    static double Function(double t)
    {
        return Math.Sign(t) * Math.Pow(Math.Abs(t), power);
    }

    // Обчислення кутової частоти
    static double Omega(int k, double T)
    {
        return 2.0 * Math.PI * k / T;
    }

    // Чисельне інтегрування методом Сімпсона
    static double Simpson(Func<double, double> f,
                          double a, double b, int m)
    {
        if (m % 2 != 0)
            m++;

        double h = (b - a) / m;
        double sum = f(a) + f(b);

        for (int i = 1; i < m; i++)
        {
            double t = a + i * h;

            if (i % 2 == 0)
                sum += 2 * f(t);
            else
                sum += 4 * f(t);
        }

        return sum * h / 3.0;
    }

    // Обчислення k-го члена інтеграла Фур'є
    static Complex FourierIntegral(int k, double T)
    {
        double omega = Omega(k, T);

        if (k == 0)
            return Complex.Zero;

        // Кількість підінтервалів
        int m = Math.Max(
            10000,
            (int)Math.Ceiling(64.0 * N * k / T)
        );

        // Дійсна частина для непарної функції
        double real = 0;

        // Уявна частина
        double imaginary = -2.0 * Simpson(
            t => Function(t) * Math.Sin(omega * t),
            0, N, m
        );

        return new Complex(real, imaginary);
    }

    // Обчислення амплітудного спектра
    static double Amplitude(Complex value)
    {
        return Math.Sqrt(
            value.Real * value.Real +
            value.Imaginary * value.Imaginary
        );
    }

    // Побудова графіка дійсної частини
    static void PlotReal(double[] omega,
                         double[] real, int T)
    {
        Plot plot = new Plot();

        var scatter = plot.Add.Scatter(omega, real);

        scatter.Color = Colors.Blue;
        scatter.LineWidth = 2;
        scatter.MarkerSize = 4;

        plot.Title($"Real part of Fourier transform, T = {T}");
        plot.XLabel("Angular frequency");
        plot.YLabel("Re F(w)");

        plot.Axes.SetLimits(
            0, omega[omega.Length - 1], -1, 1
        );

        plot.SavePng($"plots/Real_T{T}.png", 1000, 600);
    }

    // Побудова графіка амплітудного спектра
    static void PlotAmplitude(double[] omega,
                              double[] amplitude, int T)
    {
        Plot plot = new Plot();

        double[] scaled = new double[amplitude.Length];

        // Масштабування великих значень
        for (int i = 0; i < amplitude.Length; i++)
        {
            scaled[i] = amplitude[i] / 1e38;
        }

        var scatter = plot.Add.Scatter(omega, scaled);

        scatter.Color = Colors.Red;
        scatter.LineWidth = 2;
        scatter.MarkerSize = 4;

        plot.Title($"Amplitude spectrum, T = {T}");
        plot.XLabel("Angular frequency");
        plot.YLabel("|F(w)| / 10^38");

        plot.SavePng(
            $"plots/Amplitude_T{T}.png", 1000, 600
        );
    }

    // Побудова графіка початкової функції
    static void PlotOriginalFunction()
    {
    Plot plot = new Plot();

    int pointCount = 1000;

    // проміжок
    double left = -20;
    double right = 20;

    double[] xs = new double[pointCount];
    double[] ys = new double[pointCount];

    double step = (right - left) / (pointCount - 1);

    for (int i = 0; i < pointCount; i++)
    {
        double t = left + i * step;
        xs[i] = t;
        ys[i] = Function(t)/1e15; // Масштабування для кращого відображення
    }

    var scatter = plot.Add.Scatter(xs, ys);

    scatter.Color = Colors.Green;
    scatter.LineWidth = 2;
    scatter.MarkerSize = 0;

    plot.Title("Original function f(t) = t^(35/3)");
    plot.XLabel("t");
    plot.YLabel("f(t)");

    plot.SavePng("plots/Function.png", 1000, 600);
    }

    static void Main()
    {
        int[] periods = { 4, 8, 16, 32, 64, 128 };

        Directory.CreateDirectory("plots");
        PlotOriginalFunction();

        Console.WriteLine("Лабораторна робота №4");
        Console.WriteLine("Інтегральне перетворення Фур'є");
        Console.WriteLine($"Номер студента: {n}");
        Console.WriteLine($"N = {N}");
        Console.WriteLine("f(t) = t^(35/3)");

        foreach (int T in periods)
        {
            double[] omega = new double[K + 1];
            double[] real = new double[K + 1];
            double[] imaginary = new double[K + 1];
            double[] amplitude = new double[K + 1];

            Console.WriteLine($"\nПеріод T = {T}\n");

            Console.WriteLine(
                $"{"k",4} {"w",12} {"Re F(w)",16} " +
                $"{"Im F(w)",16} {"|F(w)|",16}"
            );

            for (int k = 0; k <= K; k++)
            {
                omega[k] = Omega(k, T);

                Complex result = FourierIntegral(k, T);

                real[k] = result.Real;
                imaginary[k] = result.Imaginary;
                amplitude[k] = Amplitude(result);

                Console.WriteLine(
                    $"{k,4} " +
                    $"{omega[k],12:F6} " +
                    $"{real[k],16:E6} " +
                    $"{imaginary[k],16:E6} " +
                    $"{amplitude[k],16:E6}"
                );
            }

            PlotReal(omega, real, T);
            PlotAmplitude(omega, amplitude, T);

            Console.WriteLine(
                $"Графіки для T = {T} збережено."
            );
        }

        Console.WriteLine("\nОбчислення завершено!");
        Console.WriteLine("Усі графіки збережено в папці plots.");
    }
}
