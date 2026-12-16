using System;
using ScottPlot;
using System.IO;

namespace FourierLab
{
    class Program
    {
        const int n = 17;

        static void Main(string[] args)
        {
            int N = 50;

            double[] a = new double[N + 1];
            double[] b = new double[N + 1];

            Console.WriteLine($"Variant: n = {n}");
            Console.WriteLine($"N = {N}");
            Console.WriteLine();

            a[0] = CalculateA0();
            Console.WriteLine($"a0 = {a[0]}");

            for (int k = 1; k <= N; k++)
            {
                a[k] = CalculateAk(k);
                b[k] = CalculateBk(k);

                Console.WriteLine($"k = {k}: ak = {a[k]}, bk = {b[k]}");
            }

            double x = 1.0;
            double exact = Function(x);
            double approximation = FourierApproximation(x, N, a, b);

            Console.WriteLine();
            Console.WriteLine($"x = {x}");
            Console.WriteLine($"f(x) = {exact}");
            Console.WriteLine($"S_N(x) = {approximation}");

            double relativeError = CalculateRelativeError(N, a, b);

            Console.WriteLine();
            Console.WriteLine($"Relative error = {relativeError:F6}%");

            SaveResults(N, a, b, relativeError);

            PlotApproximation(N, a, b);
            PlotHarmonics(N, a, b);
            PlotSpectrum(N, a, b);

           Console.WriteLine();
            Console.WriteLine("Files saved:");
            Console.WriteLine("- approximation.png");
            Console.WriteLine("- harmonics.png");
            Console.WriteLine("- coefficients_a.png");
            Console.WriteLine("- coefficients_b.png");
            Console.WriteLine("- results.txt");
        }

        static double Function(double x)
        {
            return n * Math.Sin(Math.PI * n * x);
        }

        //метод трапеций для численого інтегрування
        static double Integrate(Func<double, double> function, double a, double b, int steps = 100000)
        {
            double h = (b - a) / steps;
            double sum = (function(a) + function(b)) / 2.0;

            for (int i = 1; i < steps; i++)
            {
                double x = a + i * h;
                sum += function(x);
            }

            return sum * h;
        }

        static double CalculateA0()
        {
            double integral = Integrate(x => Function(x), 0, Math.PI);
            return 2.0 / Math.PI * integral;
        }

        static double CalculateAk(int k)
        {
            double integral = Integrate(x => Function(x) * Math.Cos(2 * k * x), 0, Math.PI);
            return 2.0 / Math.PI * integral;
        }

        static double CalculateBk(int k)
        {
            double integral = Integrate(x => Function(x) * Math.Sin(2 * k * x), 0, Math.PI);
            return 2.0 / Math.PI * integral;
        }

        static double FourierApproximation(double x, int N, double[] a, double[] b)
        {
            double sum = a[0] / 2.0;

            for (int k = 1; k <= N; k++)
            {
                sum += a[k] * Math.Cos(2 * k * x) + b[k] * Math.Sin(2 * k * x);
            }

            return sum;
        }

        static double CalculateRelativeError(int N, double[] a, double[] b)
        {
            double errorIntegral = Integrate(x =>
            {
                double difference = Function(x) - FourierApproximation(x, N, a, b);
                return difference * difference;
            },0, Math.PI);

            double functionIntegral = Integrate(x => Function(x) * Function(x), 0, Math.PI);

            return Math.Sqrt(errorIntegral / functionIntegral) * 100;
        }
        static void PlotApproximation(int N, double[] a, double[] b)
        {
            int points = 2000;
            double[] xs = new double[points];
            double[] exactValues = new double[points];
            double[] approximationValues = new double[points];

            for (int i = 0; i < points; i++)
            {
                double x = Math.PI * i / (points - 1);

                xs[i] = x;
                exactValues[i] = Function(x);
                approximationValues[i] = FourierApproximation(x, N, a, b);
            }

            Plot plot = new();

            var exactPlot = plot.Add.Scatter(xs, exactValues);
            exactPlot.LegendText = "f(x)";

            var approximationPlot = plot.Add.Scatter(xs, approximationValues);
            approximationPlot.LegendText = $"S{N}(x)";

            plot.Title($"Fourier Approximation, N = {N}");
            plot.XLabel("x");
            plot.YLabel("f(x)");
            plot.ShowLegend();

            plot.SavePng("approximation.png", 1200, 700);
        }
        static void PlotHarmonics(int N, double[] a, double[] b)
        {
            int points = 1000;

            double startX = 0;
            double endX = 1;

            double[] xs = new double[points];

            for (int i = 0; i < points; i++)
            {
                xs[i] = startX + (endX - startX) * i / (points - 1);
            }

            Plot plot = new();

            double[] h0 = new double[points];

            for (int i = 0; i < points; i++)
            {
                h0[i] = a[0] / 2.0;
            }

            var harmonic0 = plot.Add.Scatter(xs, h0);
            harmonic0.LegendText = "H0";

            for (int k = 1; k <= N; k++)
            {
                double[] values = new double[points];

                for (int i = 0; i < points; i++)
                {
                    double x = xs[i];

                    values[i] =
                        a[k] * Math.Cos(2 * k * x)
                        + b[k] * Math.Sin(2 * k * x);
                }

                var harmonic = plot.Add.Scatter(xs, values);
                harmonic.LegendText = $"H{k}";
            }

            double[] originalValues = new double[points];

            for (int i = 0; i < points; i++)
            {
                originalValues[i] = Function(xs[i]);
            }

            var original = plot.Add.Scatter(xs, originalValues);
            original.LegendText = "Original f(x)";
            original.LineWidth = 3;

            plot.Title($"Fourier Harmonics and Original Function, N = {N}");
            plot.XLabel("x");
            plot.YLabel("y");
            plot.ShowLegend();

            plot.SavePng("harmonics.png", 1200, 700);
        }
        static void PlotSpectrum(int N, double[] a, double[] b)
        {
            double[] kValues = new double[N + 1];
            double[] aValues = new double[N + 1];
            double[] bValues = new double[N + 1];

            for (int k = 0; k <= N; k++)
            {
                kValues[k] = k;
                aValues[k] = a[k];
                bValues[k] = k == 0 ? 0 : b[k];
            }

            Plot plotA = new();

            var aPlot = plotA.Add.Scatter(kValues, aValues);
            aPlot.LegendText = "a_k";

            plotA.Title("Fourier Coefficients a_k");
            plotA.XLabel("k");
            plotA.YLabel("a_k");
            plotA.ShowLegend();

            plotA.SavePng("coefficients_a.png", 1200, 700);


            Plot plotB = new();

            var bPlot = plotB.Add.Scatter(kValues, bValues);
            bPlot.LegendText = "b_k";

            plotB.Title("Fourier Coefficients b_k");
            plotB.XLabel("k");
            plotB.YLabel("b_k");
            plotB.ShowLegend();

            plotB.SavePng("coefficients_b.png", 1200, 700);
        }
        static void SaveResults(int N, double[] a, double[] b, double relativeError)
        {
            using StreamWriter writer = new StreamWriter("results.txt");

            writer.WriteLine($"Variant: n = {n}");
            writer.WriteLine($"N = {N}");
            writer.WriteLine();

            writer.WriteLine($"a0 = {a[0]}");
            writer.WriteLine();

            for (int k = 1; k <= N; k++)
            {
                writer.WriteLine($"k = {k}: ak = {a[k]}, bk = {b[k]}");
            }

            writer.WriteLine();
            writer.WriteLine($"Relative error = {relativeError:F6}%");
        }
    }
}
