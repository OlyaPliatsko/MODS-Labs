using System;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Collections.Generic;

internal static class FourierComparison
{
    private const double Tolerance = 1e-8;
    private const string OutputFolder = "Lab3Results";

    private record Transform(
        Complex[] Coefficients,
        long Multiplications,
        long Additions);

    private record Experiment(
        int N,
        string Name,
        Transform Dft,
        Transform Fft,
        double DftMs,
        double FftMs,
        double MaxError,
        int Repetitions);

    // 1. ГОЛОВНИЙ МЕТОД ЛАБОРАТОРНОЇ РОБОТИ №3

    public static void Run(
        Complex[] inputSignal,
        Complex[] samplesComplex)
    {
        Console.WriteLine("\n============================================================");
        Console.WriteLine("Частина IV. ЛР №3 — Швидке перетворення Фур'є");
        Console.WriteLine("============================================================");

        Directory.CreateDirectory(OutputFolder);

        Complex[] padded = ZeroPadding(inputSignal);

        Console.WriteLine(
            $"Початковий сигнал: N = {inputSignal.Length}; " +
            $"після доповнення нулями: N = {padded.Length}.");

        Console.WriteLine(
            "ДПФ та ШПФ порівнюються на однакових відліках.");

        Console.WriteLine(
            "Операції: комплексні множення, додавання та віднімання.");

        Console.WriteLine(
            "Поворотні множники готуються до вимірювання часу.");

        Console.WriteLine(
            "Нормування 1/N не входить у лічильники операцій.");

        var results = new List<Experiment>();

        // Сигнал із другої частини ЛР №2: N = 8

        Experiment e8 = Compare(
            samplesComplex,
            "ЛР №2, частина II",
            true);

        results.Add(e8);

        SaveSpectra(e8, "lab2_signal8");

        // Сигнал із першої частини ЛР №2: N = 27 -> 32

        Experiment e32 = Compare(
            padded,
            "ЛР №2, частина I (Zero Padding)",
            true);

        results.Add(e32);

        SaveSpectra(e32, "lab2_padded32");

        // Додаткові експерименти

        foreach (int n in new[] { 16, 64, 128, 256, 512, 1024 })
        {
            results.Add(
                Compare(
                    GenerateSignal(n),
                    "Гармонічний сигнал",
                    false));
        }

        Experiment[] sorted = results
            .OrderBy(e => e.N)
            .ToArray();

        PrintSummary(sorted);
        SaveComparisonPlots(sorted);
        SaveCsv(sorted);

        Console.WriteLine(
            $"\nГрафіки та CSV збережено: " +
            $"{Path.GetFullPath(OutputFolder)}");

        Console.WriteLine(
            sorted.All(e => e.MaxError < Tolerance)
                ? "Усі результати ДПФ і ШПФ збігаються із заданою точністю."
                : "Увага: принаймні в одному досліді похибка завелика.");
    }

    // 2. ПОВОРОТНІ МНОЖНИКИ

    private static Complex[] CreateWeights(int n)
    {
        var weights = new Complex[n];

        for (int k = 0; k < n; k++)
        {
            double angle = -2.0 * Math.PI * k / n;

            weights[k] = new Complex(
                Math.Cos(angle),
                Math.Sin(angle));
        }

        return weights;
    }

    // 3. ДИСКРЕТНЕ ПЕРЕТВОРЕННЯ ФУР'Є

    private static Transform DFT(
        Complex[] signal,
        Complex[] weights)
    {
        int n = signal.Length;

        var result = new Complex[n];

        long multiplications = 0;
        long additions = 0;

        for (int k = 0; k < n; k++)
        {
            // Перший доданок записуємо одразу.

            Complex sum = signal[0] * weights[0];

            multiplications++;

            for (int m = 1; m < n; m++)
            {
                int index = (int)((long)k * m % n);

                Complex term = signal[m] * weights[index];

                multiplications++;

                sum += term;

                additions++;
            }

            // Нормування

            result[k] = sum / n;
        }

        return new Transform(
            result,
            multiplications,
            additions);
    }
    // 4. БІТОВА ПЕРЕСТАНОВКА
    private static int ReverseBits(int number, int bits)
    {
        int reversed = 0;

        for (int i = 0; i < bits; i++)
        {
            reversed = (reversed << 1) | (number & 1);

            number >>= 1;
        }

        return reversed;
    }

    // 5. ШВИДКЕ ПЕРЕТВОРЕННЯ ФУР'Є


    private static Transform FFT(
        Complex[] signal,
        Complex[] weights)
    {
        int n = signal.Length;

        if (n == 0 || (n & (n - 1)) != 0)
        {
            throw new ArgumentException(
                "Для radix-2 ШПФ N має бути степенем двійки.");
        }

        var result = new Complex[n];

        long multiplications = 0;
        long additions = 0;

        int bits = (int)Math.Log2(n);

        // Крок 1. Бітова перестановка.

        for (int i = 0; i < n; i++)
        {
            int reversed = ReverseBits(i, bits);

            result[reversed] = signal[i];
        }

        // Крок 2. Послідовне виконання рівнів ШПФ.
        // Довжини блоків: 2, 4, 8, ..., N.

        for (int length = 2;
             length <= n;
             length *= 2)
        {
            int half = length / 2;

            int step = n / length;

            for (int start = 0;
                 start < n;
                 start += length)
            {
                for (int j = 0; j < half; j++)
                {
                    Complex a = result[start + j];

                    Complex b =
                        result[start + j + half];

                    Complex w = weights[j * step];

                    // Операція "метелик"

                    Complex t = w * b;

                    multiplications++;

                    result[start + j] = a + t;

                    result[start + j + half] = a - t;

                    additions += 2;
                }
            }

            if (length == n)
                break;
        }

        // Крок 3. Нормування.

        for (int k = 0; k < n; k++)
        {
            result[k] /= n;
        }

        return new Transform(
            result,
            multiplications,
            additions);
    }

    // 6. ДОПОВНЕННЯ СИГНАЛУ НУЛЯМИ

    private static Complex[] ZeroPadding(
        Complex[] signal)
    {
        int n = 1;

        while (n < signal.Length)
        {
            n *= 2;
        }

        var padded = new Complex[n];

        Array.Copy(
            signal,
            padded,
            signal.Length);

        return padded;
    }

    // 7. ГЕНЕРУВАННЯ ГАРМОНІЧНОГО СИГНАЛУ

    private static Complex[] GenerateSignal(int n)
    {
        var signal = new Complex[n];

        for (int m = 0; m < n; m++)
        {
            double angle =
                2.0 * Math.PI * 3 * m / n;

            double value =
                2 * Math.Cos(angle) + Math.Sin(angle);

            signal[m] = new Complex(value, 0);
        }

        return signal;
    }

    // 8. ВИМІРЮВАННЯ ЧАСУ

    private static double MeasureTime(
        Func<Transform> algorithm,
        int repetitions)
    {
        // Прогрів JIT-компілятора.

        for (int i = 0; i < 10; i++)
        {
            algorithm();
        }

        Transform? last = null;

        Stopwatch timer = Stopwatch.StartNew();

        for (int i = 0; i < repetitions; i++)
        {
            last = algorithm();
        }

        timer.Stop();

        GC.KeepAlive(last);

        return timer.Elapsed.TotalMilliseconds
               / repetitions;
    }

    // 9. ПОРІВНЯННЯ ДПФ ТА ШПФ


    private static Experiment Compare(
        Complex[] signal,
        string name,
        bool printDetails)
    {
        int n = signal.Length;

        Complex[] weights = CreateWeights(n);

        Transform dft = DFT(signal, weights);

        Transform fft = FFT(signal, weights);

        int repeats = n <= 32 ? 2000
                    : n <= 256 ? 200
                    : 30;

        double dftMs = MeasureTime(
            () => DFT(signal, weights),
            repeats);

        double fftMs = MeasureTime(
            () => FFT(signal, weights),
            repeats);

        // Максимальна абсолютна різниця.

        double maxError = dft.Coefficients
            .Zip(
                fft.Coefficients,
                (a, b) => Complex.Abs(a - b))
            .Max();

        // Перевірка лічильників за теоретичними формулами.

        int levels = (int)Math.Log2(n);

        if (dft.Multiplications != (long)n * n ||
            dft.Additions != (long)n * (n - 1) ||
            fft.Multiplications != (long)n * levels / 2 ||
            fft.Additions != (long)n * levels)
        {
            throw new InvalidOperationException(
                "Лічильники операцій не збігаються з теорією.");
        }

        if (printDetails)
        {
            Console.WriteLine($"\n{name}; N = {n}");

            Console.WriteLine(
                "Відліки: " +
                string.Join(", ", signal.Select(FormatComplex)));

            Console.WriteLine(
                $"{"k",3} | {"ДПФ",25} | " +
                $"{"ШПФ",25} | {"|Різниця|",12}");

            Console.WriteLine(new string('-', 77));

            for (int k = 0; k < n; k++)
            {
                double difference = Complex.Abs(
                    dft.Coefficients[k] -
                    fft.Coefficients[k]);

                Console.WriteLine(
                    $"{k,3} | " +
                    $"{FormatComplex(dft.Coefficients[k]),25} | " +
                    $"{FormatComplex(fft.Coefficients[k]),25} | " +
                    $"{difference,12:E3}");
            }

            Console.WriteLine(
                $"Максимальна похибка: {maxError:E3}");
        }

        return new Experiment(
            n,
            name,
            dft,
            fft,
            dftMs,
            fftMs,
            maxError,
            repeats);
    }

    // 10. ФОРМАТУВАННЯ КОМПЛЕКСНИХ ЧИСЕЛ

    private static string FormatComplex(Complex value)
    {
        double re =
            Math.Abs(value.Real) < Tolerance
                ? 0 : value.Real;

        double im =
            Math.Abs(value.Imaginary) < Tolerance
                ? 0 : value.Imaginary;

        string sign = im < 0 ? "-" : "+";

        return $"{re:F6} {sign} {Math.Abs(im):F6}j";
    }

    // 11. ТАБЛИЦІ РЕЗУЛЬТАТІВ


    private static void PrintSummary(Experiment[] results)
    {
        // 1. КОМПЛЕКСНІ МНОЖЕННЯ

        Console.WriteLine("\nКІЛЬКІСТЬ КОМПЛЕКСНИХ МНОЖЕНЬ");

        Console.WriteLine(
            $"{"N",6} | {"ДПФ",15} | {"ШПФ",15} | {"ДПФ / ШПФ",15}");

        Console.WriteLine(new string('-', 60));

        foreach (Experiment e in results)
        {
            double multRatio =
                (double)e.Dft.Multiplications /
                e.Fft.Multiplications;

            Console.WriteLine(
                $"{e.N,6} | " +
                $"{e.Dft.Multiplications,15} | " +
                $"{e.Fft.Multiplications,15} | " +
                $"{multRatio,15:F2}");
        }

        // 2. КОМПЛЕКСНІ ДОДАВАННЯ ТА ВІДНІМАННЯ

        Console.WriteLine(
            "\nКІЛЬКІСТЬ КОМПЛЕКСНИХ ДОДАВАНЬ ТА ВІДНІМАНЬ");

        Console.WriteLine(
            $"{"N",6} | {"ДПФ",15} | {"ШПФ",15} | {"ДПФ / ШПФ",15}");

        Console.WriteLine(new string('-', 60));

        foreach (Experiment e in results)
        {
            double addRatio =
                (double)e.Dft.Additions /
                e.Fft.Additions;

            Console.WriteLine(
                $"{e.N,6} | " +
                $"{e.Dft.Additions,15} | " +
                $"{e.Fft.Additions,15} | " +
                $"{addRatio,15:F2}");
        }

        // 3. СЕРЕДНІЙ ЧАС ТА ТОЧНІСТЬ

        Console.WriteLine("\nСЕРЕДНІЙ ЧАС ТА ТОЧНІСТЬ");

        Console.WriteLine(
            $"{"N",6} | {"ДПФ, мс",14} | " +
            $"{"ШПФ, мс",14} | " +
            $"{"Прискорення",12} | " +
            $"{"Макс. похибка",14} | " +
            $"{"Повторів",8}");

        Console.WriteLine(new string('-', 83));

        foreach (Experiment e in results)
        {
            double speedup =
                e.FftMs > 0
                    ? e.DftMs / e.FftMs
                    : double.NaN;

            Console.WriteLine(
                $"{e.N,6} | " +
                $"{e.DftMs,14:F8} | " +
                $"{e.FftMs,14:F8} | " +
                $"{speedup,12:F2} | " +
                $"{e.MaxError,14:E3} | " +
                $"{e.Repetitions,8}");
        }
    }

    // 12. ОБЧИСЛЕННЯ ФАЗИ

    private static double Phase(Complex value)
    {
        // Фаза нульового коефіцієнта не визначена.

        if (value.Magnitude < Tolerance)
            return double.NaN;

        double phase = value.Phase;

        // -π та +π відповідають одній фазі.

        if (Math.Abs(Math.Abs(phase) - Math.PI) < Tolerance)
            return Math.PI;

        return phase;
    }

    // 13. ЗБЕРЕЖЕННЯ СПЕКТРІВ
    private static void SaveSpectra(
        Experiment e,
        string prefix)
    {
        SaveSpectrum(
            e,
            prefix + "_amplitude.png",
            false);

        SaveSpectrum(
            e,
            prefix + "_phase.png",
            true);
    }
    // 14. ПОБУДОВА АМПЛІТУДНОГО ТА ФАЗОВОГО СПЕКТРІВ

    private static void SaveSpectrum(
        Experiment e,
        string filename,
        bool phase)
    {
        ScottPlot.Plot plot = new();

        var fftX = new List<double>();
        var fftY = new List<double>();

        var dftX = new List<double>();
        var dftY = new List<double>();

        for (int k = 0; k < e.N; k++)
        {
            double a = phase
                ? Phase(e.Dft.Coefficients[k])
                : e.Dft.Coefficients[k].Magnitude;

            double b = phase
                ? Phase(e.Fft.Coefficients[k])
                : e.Fft.Coefficients[k].Magnitude;

            // Вертикальні лінії ДПФ.

            if (!double.IsNaN(a))
            {
                if (!phase && a < Tolerance)
                    a = 0;

                var line = plot.Add.ScatterLine(
                    new double[] { k, k },
                    new double[] { 0, a });

                line.Color = ScottPlot.Colors.Blue;
                line.LineWidth = 1.6f;

                dftX.Add(k);
                dftY.Add(a);
            }

            // Значення ШПФ.

            if (!double.IsNaN(b))
            {
                if (!phase && b < Tolerance)
                    b = 0;

                fftX.Add(k);
                fftY.Add(b);
            }
        }

        // Великі сині маркери ДПФ.

        if (dftX.Count > 0)
        {
            var markers = plot.Add.ScatterPoints(
                dftX.ToArray(),
                dftY.ToArray());

            markers.Color = ScottPlot.Colors.Blue;
            markers.MarkerSize = 11;
            markers.LegendText = "DFT";
        }

        // Менші помаранчеві маркери ШПФ.

        if (fftX.Count > 0)
        {
            var markers = plot.Add.ScatterPoints(
                fftX.ToArray(),
                fftY.ToArray());

            markers.Color = ScottPlot.Colors.Orange;
            markers.MarkerSize = 5;
            markers.LegendText = "FFT";
        }

        plot.Title(
            $"{(phase ? "Phase" : "Amplitude")} Spectrum: " +
            $"DFT vs FFT (N = {e.N})");

        plot.XLabel("Harmonic number k");

        plot.YLabel(
            phase ? "Phase (rad)" : "Magnitude |Ck|");

        // Цілі номери гармонік по осі X.

        double[] harmonics = Enumerable.Range(0, e.N)
            .Select(k => (double)k)
            .ToArray();

        SetTicks(
            plot,
            harmonics,
            harmonics.Select(k => k.ToString("F0")).ToArray());

        plot.Axes.SetLimitsX(-0.5, e.N - 0.5);

        // Налаштування осі Y.

        if (phase)
        {
            plot.Axes.SetLimitsY(-3.4, 3.4);

            double[] phaseTicks =
            {
                -Math.PI,
                -Math.PI / 2,
                0,
                Math.PI / 2,
                Math.PI
            };

            string[] phaseLabels =
            {
                "-π",
                "-π/2",
                "0",
                "π/2",
                "π"
            };

            var ticks =
                new ScottPlot.TickGenerators.NumericManual();

            for (int i = 0; i < phaseTicks.Length; i++)
            {
                ticks.AddMajor(
                    phaseTicks[i],
                    phaseLabels[i]);
            }

            plot.Axes.Left.TickGenerator = ticks;
        }
        else
        {
            double max = Math.Max(
                0.1,
                Math.Max(
                    dftY.DefaultIfEmpty(0).Max(),
                    fftY.DefaultIfEmpty(0).Max()));

            SetPositiveAxis(
                plot,
                max * 1.18,
                true);
        }

        // Легенда всередині графіка.

        if (dftX.Count > 0 || fftX.Count > 0)
        {
            StyleLegend(
                plot,
                phase
                    ? ScottPlot.Alignment.UpperLeft
                    : ScottPlot.Alignment.UpperCenter);
        }

        plot.SavePng(
            Path.Combine(OutputFolder, filename),
            1400,
            800);
    }

    // 15. НАЛАШТУВАННЯ ПОДІЛОК ОСІ X

    private static void SetTicks(
        ScottPlot.Plot plot,
        double[] positions,
        string[] labels)
    {
        var ticks =
            new ScottPlot.TickGenerators.NumericManual();

        for (int i = 0; i < positions.Length; i++)
        {
            ticks.AddMajor(
                positions[i],
                labels[i]);
        }

        plot.Axes.Bottom.TickGenerator = ticks;
    }
    // 16. ЄДИНИЙ СТИЛЬ ЛЕГЕНДИ

    private static void StyleLegend(
        ScottPlot.Plot plot,
        ScottPlot.Alignment alignment)
    {
        plot.ShowLegend(
            alignment,
            ScottPlot.Orientation.Horizontal);

        plot.Legend.FontSize = 16;

        plot.Legend.OutlineColor = ScottPlot.Colors.Gray;

        plot.Legend.OutlineWidth = 1;
    }

    // 17. НАЛАШТУВАННЯ НЕВІД'ЄМНОЇ ОСІ Y

    private static void SetPositiveAxis(
        ScottPlot.Plot plot,
        double upper,
        bool margin)
    {
        // Обираємо зручний крок поділок.

        double rawStep = upper / 7;

        double power = Math.Pow(
            10,
            Math.Floor(Math.Log10(rawStep)));

        double ratio = rawStep / power;

        double step =
            (ratio <= 1 ? 1 :
             ratio <= 2 ? 2 :
             ratio <= 2.5 ? 2.5 :
             ratio <= 5 ? 5 : 10) * power;

        int count =
            (int)Math.Floor(upper / step + 1e-10);

        var ticks =
            new ScottPlot.TickGenerators.NumericManual();

        for (int i = 0; i <= count; i++)
        {
            double value = i * step;

            string label = value.ToString(
                "#,##0.######",
                CultureInfo.InvariantCulture);

            ticks.AddMajor(value, label);
        }

        plot.Axes.Left.TickGenerator = ticks;

        // Невеликий відступ потрібен, щоб маркери
        // біля нуля не обрізалися.

        plot.Axes.SetLimitsY(
            margin ? -upper * 0.025 : 0,
            upper);
    }

    // 18. ПОБУДОВА ВСІХ ГРАФІКІВ ПОРІВНЯННЯ

    private static void SaveComparisonPlots(
        Experiment[] e)
    {
        double[] n = e
            .Select(x => (double)x.N)
            .ToArray();

        double[] dm = e
            .Select(x => (double)x.Dft.Multiplications)
            .ToArray();

        double[] fm = e
            .Select(x => (double)x.Fft.Multiplications)
            .ToArray();

        double[] da = e
            .Select(x => (double)x.Dft.Additions)
            .ToArray();

        double[] fa = e
            .Select(x => (double)x.Fft.Additions)
            .ToArray();

        double[] dt = e
            .Select(x => x.DftMs)
            .ToArray();

        double[] ft = e
            .Select(x => x.FftMs)
            .ToArray();

        // Графік кількості множень.

        SaveLines(
            n, dm, fm,
            "Complex Multiplications: DFT vs FFT",
            "Complex multiplications",
            "multiplications.png");

        // Графік кількості додавань.

        SaveLines(
            n, da, fa,
            "Complex Additions and Subtractions: DFT vs FFT",
            "Complex additions/subtractions",
            "additions.png");

        // Графік часу виконання.

        SaveLines(
            n, dt, ft,
            "Average Execution Time: DFT vs FFT",
            "Time (ms)",
            "execution_time.png");

        // Логарифмічний графік множень.

        SaveLines(
            n, dm, fm,
            "Complex Multiplications: DFT vs FFT (log-log)",
            "Complex multiplications (log scale)",
            "multiplications_log10.png",
            true);

        // Логарифмічний графік додавань.

        SaveLines(
            n, da, fa,
            "Complex Additions and Subtractions: DFT vs FFT (log-log)",
            "Complex additions/subtractions (log scale)",
            "additions_log10.png",
            true);

        // Коефіцієнт прискорення.

        double[] speedup = e
            .Select(x => x.FftMs > 0
                ? x.DftMs / x.FftMs
                : double.NaN)
            .ToArray();

        SaveSingleSeries(
            n,
            speedup,
            "FFT Speedup Relative to DFT",
            "Speedup (DFT time / FFT time)",
            "speedup.png",
            true);

        // Максимальна абсолютна різниця.
        // Масштабуємо значення на 10^16.

        double[] errors = e
            .Select(x => x.MaxError * 1e16)
            .ToArray();

        SaveSingleSeries(
            n,
            errors,
            "Maximum Absolute Difference: DFT vs FFT",
            "Maximum absolute difference (× 10⁻¹⁶)",
            "max_error.png",
            false);
    }

    // 19. ДОДАВАННЯ ЛІНІЇ ТА МАРКЕРІВ

    private static void AddSeries(
        ScottPlot.Plot plot,
        double[] x,
        double[] y,
        ScottPlot.Color color,
        string label)
    {
        var line = plot.Add.ScatterLine(x, y);

        line.Color = color;

        line.LineWidth = 2.5f;

        line.LegendText = label;

        var points = plot.Add.ScatterPoints(x, y);

        points.Color = color;

        points.MarkerSize = 8;
    }

    // 20. ЛОГАРИФМІЧНА ВІСЬ X

    private static double[] SetSizeAxis(
        ScottPlot.Plot plot,
        double[] n)
    {
        double[] x = n
            .Select(v => Math.Log2(v))
            .ToArray();

        SetTicks(
            plot,
            x,
            n.Select(v => v.ToString("F0")).ToArray());

        plot.XLabel(
            "Number of samples N (log2 scale)");

        plot.Axes.SetLimitsX(
            x.Min() - 0.3,
            x.Max() + 0.3);

        return x;
    }

    // 21. ГРАФІКИ ПОРІВНЯННЯ ДПФ І ШПФ

    private static void SaveLines(
        double[] n,
        double[] yDft,
        double[] yFft,
        string title,
        string yLabel,
        string filename,
        bool logY = false)
    {
        ScottPlot.Plot plot = new();

        double[] x = SetSizeAxis(plot, n);

        // Логарифмічний масштаб осі Y.

        if (logY)
        {
            yDft = yDft
                .Select(v => Math.Log10(v))
                .ToArray();

            yFft = yFft
                .Select(v => Math.Log10(v))
                .ToArray();

            double minLog =
                Math.Min(yDft.Min(), yFft.Min());

            double maxLog =
                Math.Max(yDft.Max(), yFft.Max());

            int low = (int)Math.Floor(minLog);

            int high = (int)Math.Ceiling(maxLog);

            var ticks =
                new ScottPlot.TickGenerators.NumericManual();

            for (int p = low; p <= high; p++)
            {
                string label = Math.Pow(10, p).ToString(
                    "N0",
                    CultureInfo.InvariantCulture);

                ticks.AddMajor(p, label);
            }

            plot.Axes.Left.TickGenerator = ticks;

            plot.Axes.SetLimitsY(
                Math.Min(low, minLog - 0.15),
                maxLog + 0.25);
        }
        else
        {
            double max =
                Math.Max(yDft.Max(), yFft.Max());

            SetPositiveAxis(
                plot,
                max > 0 ? max * 1.12 : 1,
                true);
        }

        // ДПФ — синій колір.

        AddSeries(
            plot,
            x,
            yDft,
            ScottPlot.Colors.Blue,
            "DFT");

        // ШПФ — помаранчевий колір.

        AddSeries(
            plot,
            x,
            yFft,
            ScottPlot.Colors.Orange,
            "FFT");

        plot.Title(title);

        plot.YLabel(yLabel);

        StyleLegend(
            plot,
            ScottPlot.Alignment.UpperLeft);

        plot.SavePng(
            Path.Combine(OutputFolder, filename),
            1400,
            800);
    }

    // 22. ГРАФІКИ ПРИСКОРЕННЯ ТА ПОХИБКИ

    private static void SaveSingleSeries(
        double[] n,
        double[] y,
        string title,
        string yLabel,
        string filename,
        bool speedup)
    {
        ScottPlot.Plot plot = new();

        double[] x = SetSizeAxis(plot, n);

        double max = y
            .Where(double.IsFinite)
            .DefaultIfEmpty(0)
            .Max();

        if (speedup)
        {
            // Горизонтальна лінія однакової швидкодії.

            var reference = plot.Add.ScatterLine(
                new double[]
                {
                    x.Min() - 0.3,
                    x.Max() + 0.3
                },
                new double[] { 1, 1 });

            reference.Color = ScottPlot.Colors.Gray;

            reference.LineWidth = 1.5f;

            reference.LegendText = "Equal time (1x)";

            max = Math.Max(max, 1);
        }

        AddSeries(
            plot,
            x,
            y,
            speedup
                ? ScottPlot.Colors.Orange
                : ScottPlot.Colors.Blue,
            speedup
                ? "DFT time / FFT time"
                : "Max absolute difference");

        SetPositiveAxis(
            plot,
            max > 0 ? max * 1.12 : 1,
            true);

        plot.Title(title);

        plot.YLabel(yLabel);

        // Для графіка похибки легенда зайва,
        // оскільки на ньому лише одна крива.

        if (speedup)
        {
            StyleLegend(
                plot,
                ScottPlot.Alignment.UpperLeft);
        }

        plot.SavePng(
            Path.Combine(OutputFolder, filename),
            1400,
            800);
    }

    // 23. ЗБЕРЕЖЕННЯ РЕЗУЛЬТАТІВ У CSV

   private static void SaveCsv(Experiment[] results)
{
    using var writer = new StreamWriter(
        Path.Combine(OutputFolder, "comparison.csv"));

    writer.WriteLine(
        "N,DFT_multiplications,FFT_multiplications," +
        "DFT_additions,FFT_additions,DFT_ms,FFT_ms," +
        "speedup,max_error,repetitions");

    foreach (Experiment e in results)
    {
        double speedup = e.FftMs > 0
            ? e.DftMs / e.FftMs
            : double.NaN;

        writer.WriteLine(
            FormattableString.Invariant(
                $"{e.N},{e.Dft.Multiplications},{e.Fft.Multiplications},{e.Dft.Additions},{e.Fft.Additions},{e.DftMs:R},{e.FftMs:R},{speedup:R},{e.MaxError:R},{e.Repetitions}"));
    }
}
}
