using System;
using System.Diagnostics;
using System.Globalization;
using System.Linq;
using System.Numerics;

const int variant = 17;
const double tolerance = 1e-8;

// частина 1 Дискретне перетворення Фур'є  

int N = 10 + variant;
Complex[] inputSignal = new Complex[N];

Console.WriteLine("Частина I. Дискретне перетворення Фур'є");
Console.WriteLine($"Варіант: {variant}; кількість відліків: {N}\n");
Console.WriteLine("Оберіть тип вхідного сигналу:");
Console.WriteLine("1. Тестовий (дійсний)");
Console.WriteLine("2. Випадковий (дійсний)");
Console.WriteLine("3. Ввести дійсний сигнал вручну");
Console.WriteLine("4. Ввести комплексний сигнал вручну");

string? choice;
do
{
    Console.Write("Ваш вибір (1-4): ");
    choice = Console.ReadLine();
    if (choice is not ("1" or "2" or "3" or "4"))
        Console.WriteLine("Оберіть число від 1 до 4.");
} while (choice is not ("1" or "2" or "3" or "4"));

Random random = new Random(variant);

for (int m = 0; m < N; m++)
{
    switch (choice)
    {
        case "1":
            double angle = 2 * Math.PI * 3 * m / N;
            inputSignal[m] = new Complex(
                2 * Math.Cos(angle) + Math.Sin(angle), 0);
            break;

        case "2":
            inputSignal[m] = new Complex(random.Next(-5, 6), 0);
            break;

        case "3":
            inputSignal[m] = new Complex(ReadNumber($"f[{m}] = "), 0);
            break;

        case "4":
            Console.WriteLine($"\nВідлік f[{m}]:");
            double real = ReadNumber("  Дійсна частина: ");
            double imaginary = ReadNumber("  Уявна частина: ");
            inputSignal[m] = new Complex(real, imaginary);
            break;
    }
}

Console.WriteLine("\nВхідні відліки:");
for (int m = 0; m < N; m++)
    Console.WriteLine($"f[{m,2}] = {FormatComplex(inputSignal[m])}");

Complex[] coefficientsI = new Complex[N];
double[] amplitudes = new double[N];
double[] phases = new double[N];

Console.WriteLine("\nКоефіцієнти ДПФ:");
for (int k = 0; k < N; k++)
{
    Complex coefficient = CalculateCoefficient(inputSignal, k);
    coefficientsI[k] = coefficient;

    double magnitude = coefficient.Magnitude;
    amplitudes[k] = magnitude < tolerance ? 0 : magnitude;
    phases[k] = magnitude < tolerance ? double.NaN : coefficient.Phase;

    Console.WriteLine($"C[{k,2}] = {FormatComplex(coefficient)}" +
        $" | Модуль: {amplitudes[k]:F4}" +
        $" | Фаза: {(double.IsNaN(phases[k]) ? "не визначена" : $"{phases[k]:F4} рад")}");
}

// Амплітудний спектр: лінії від нуля до амплітуди + маркери.
ScottPlot.Plot amplitudePlot = new();
for (int k = 0; k < N; k++)
{
    var line = amplitudePlot.Add.ScatterLine(
        new double[] { k, k },
        new double[] { 0, amplitudes[k] });
    line.Color = ScottPlot.Colors.Blue;
    line.LineWidth = 1.6f;

    var marker = amplitudePlot.Add.ScatterPoints(
        new double[] { k },
        new double[] { amplitudes[k] });
    marker.Color = ScottPlot.Colors.Blue;
    marker.MarkerSize = 7;
}
amplitudePlot.Title("Amplitude Spectrum");
amplitudePlot.XLabel("Harmonic number k");
amplitudePlot.YLabel("Magnitude |Ck|");
amplitudePlot.Axes.SetLimitsX(-0.5, N - 0.5);
amplitudePlot.Axes.SetLimitsY(-0.05, Math.Max(0.2, amplitudes.Max() * 1.15));
amplitudePlot.SavePng("amplitude_spectrum.png", 1400, 800);

// Фазовий спектр: для нульового коефіцієнта фаза не визначена.
ScottPlot.Plot phasePlot = new();
for (int k = 0; k < N; k++)
{
    if (double.IsNaN(phases[k]))
        continue;

    var line = phasePlot.Add.ScatterLine(
        new double[] { k, k },
        new double[] { 0, phases[k] });
    line.Color = ScottPlot.Colors.Blue;
    line.LineWidth = 1.6f;

    var marker = phasePlot.Add.ScatterPoints(
        new double[] { k },
        new double[] { phases[k] });
    marker.Color = ScottPlot.Colors.Blue;
    marker.MarkerSize = 7;
}
phasePlot.Title("Phase Spectrum");
phasePlot.XLabel("Harmonic number k");
phasePlot.YLabel("Phase (rad)");
phasePlot.Axes.SetLimitsX(-0.5, N - 0.5);
phasePlot.Axes.SetLimitsY(-Math.PI, Math.PI);
phasePlot.SavePng("phase_spectrum.png", 1400, 800);

// Вимірюємо лише обчислення ДПФ, без побудови графіків і виводу.
const int repetitions = 500;
Complex benchmarkResult = Complex.Zero;

// Прогрів першого виклику.
for (int k = 0; k < N; k++)
    benchmarkResult = CalculateCoefficient(inputSignal, k);

Stopwatch stopwatch = Stopwatch.StartNew();
for (int repeat = 0; repeat < repetitions; repeat++)
{
    for (int k = 0; k < N; k++)
        benchmarkResult = CalculateCoefficient(inputSignal, k);
}
stopwatch.Stop();
GC.KeepAlive(benchmarkResult);

long terms = (long)N * N;
Console.WriteLine("\nПоказники обчислення ДПФ:");
Console.WriteLine($"Середній час одного ДПФ: {stopwatch.Elapsed.TotalMilliseconds / repetitions:F6} мс");
Console.WriteLine($"Членів у всіх сумах: {terms}");
Console.WriteLine($"Комплексних множень: {terms}");
Console.WriteLine($"Комплексних додавань: {terms}");
Console.WriteLine($"Еквівалент основних дійсних множень: {4 * terms}");
Console.WriteLine($"Еквівалент основних дійсних додавань: {4 * terms}");
Console.WriteLine("Не враховано обчислення кутів, sin, cos і ділення на N.");
Console.WriteLine("Збережено: amplitude_spectrum.png, phase_spectrum.png");

// частина 2 Відновлення аналогового сигналу

Console.WriteLine("\nЧастина II. Відновлення аналогового сигналу");

int sourceNumber = 96 + variant;
string binary = Convert.ToString(sourceNumber, 2).PadLeft(8, '0');
char[] bits = binary.ToCharArray();

// Розряди нумеруємо справа наліво, тому 8-й — крайній лівий.
bits[0] = variant % 2 == 1 ? '1' : '0';

double[] samples = Array.ConvertAll(bits, bit => (double)(bit - '0'));
Complex[] samplesComplex = Array.ConvertAll(samples, value => new Complex(value, 0));

Console.WriteLine($"N = 96 + {variant} = {sourceNumber}");
Console.WriteLine($"Двійковий запис: {binary}");
Console.WriteLine($"Після встановлення 8-го біта: {new string(bits)}");
Console.WriteLine("Відліки: " + string.Join(", ", samples));

Complex[] coefficientsII = new Complex[samples.Length];
Console.WriteLine("\nКоефіцієнти ДПФ для 8 відліків:");
for (int k = 0; k < samples.Length; k++)
{
    Complex coefficient = CalculateCoefficient(samplesComplex, k);
    coefficientsII[k] = coefficient;

    double magnitude = coefficient.Magnitude;
    string phaseText = magnitude < tolerance
        ? "не визначена"
        : $"{coefficient.Phase:F4} рад";

    Console.WriteLine($"C[{k}] = {FormatComplex(coefficient)}" +
        $" | Модуль: {magnitude:F4} | Фаза: {phaseText}");
}

// Приймаємо Tδ = 1, тому Tc = 8.
double period = samples.Length;
int half = samples.Length / 2;

Console.WriteLine("\nАналітичний вираз s(t) (округлено):");
Console.Write($"s(t) = {coefficientsII[0].Real:F4}");
for (int k = 1; k < half; k++)
{
    double amplitude = 2 * coefficientsII[k].Magnitude;
    double phase = coefficientsII[k].Phase;
    string sign = phase >= 0 ? "+" : "-";

    Console.Write($" + {amplitude:F4}·cos(2π·{k}·t/{period:F0} {sign} {Math.Abs(phase):F4})");
}
double nyquist = coefficientsII[half].Real;
Console.WriteLine($" {(nyquist < 0 ? "-" : "+")} {Math.Abs(nyquist):F4}·cos(2π·{half}·t/{period:F0})");

Console.WriteLine("\nПеревірка s(t) у точках дискретизації:");
for (int m = 0; m < samples.Length; m++)
{
    double value = RestoreAnalogSignal(coefficientsII, m, period);
    Console.WriteLine($"s({m}) = {value:F4}; початковий відлік = {samples[m]:F4}");
}

int pointCount = 401;
double[] times = new double[pointCount];
double[] restoredValues = new double[pointCount];
for (int i = 0; i < pointCount; i++)
{
    times[i] = i * period / (pointCount - 1);
    restoredValues[i] = RestoreAnalogSignal(coefficientsII, times[i], period);
}

double[] sampleTimes = Enumerable.Range(0, samples.Length)
    .Select(m => (double)m).ToArray();

ScottPlot.Plot restoredPlot = new();
var curve = restoredPlot.Add.ScatterLine(times, restoredValues);
curve.Color = ScottPlot.Colors.Blue;
curve.LineWidth = 2.5f;
curve.LegendText = "Restored signal";

var sampleMarkers = restoredPlot.Add.ScatterPoints(sampleTimes, samples);
sampleMarkers.Color = ScottPlot.Colors.Orange;
sampleMarkers.MarkerSize = 10;
sampleMarkers.LegendText = "Original samples";

restoredPlot.Title("Restored Analog Signal");
restoredPlot.XLabel("Time t");
restoredPlot.YLabel("s(t)");
restoredPlot.Axes.SetLimitsX(0, period);
restoredPlot.Axes.SetLimitsY(-0.2, 1.2);
restoredPlot.ShowLegend();
restoredPlot.SavePng("restored_signal.png", 1400, 800);
Console.WriteLine("Збережено: restored_signal.png");

// частина 3 Обернене ДПФ

Console.WriteLine("\nЧастина III. Обернене ДПФ");
double maxError = 0;
for (int m = 0; m < samples.Length; m++)
{
    Complex restored = InverseDFT(coefficientsII, m);
    double error = Complex.Abs(restored - samplesComplex[m]);
    maxError = Math.Max(maxError, error);

    double realValue = Math.Abs(restored.Real) < tolerance ? 0 : restored.Real;
    Console.WriteLine($"s[{m}] = {realValue:F4} | Початкове: {samples[m]:F4} | Похибка: {error:E2}");
}

Console.WriteLine($"\nМаксимальна похибка: {maxError:E2}");
Console.WriteLine("Аналітичні формули перших двох відліків:");
Console.WriteLine("s(0) = Σ Ck");
Console.WriteLine("s(Tδ) = Σ Ck·exp(j·2πk/8)");
Console.WriteLine($"Обчислені значення: s(0) = {InverseDFT(coefficientsII, 0).Real:F4}, " +
    $"s(Tδ) = {InverseDFT(coefficientsII, 1).Real:F4}");
Console.WriteLine(maxError < tolerance
    ? "Усі відліки відновлено правильно."
    : "Увага: похибка перевищує задану точність.");

// Частина IV. Лабораторна робота №3: ШПФ
FourierComparison.Run(inputSignal, samplesComplex);

// додаткові функції

static Complex CalculateTerm(Complex value, int k, int m, int count)
{
    double angle = 2 * Math.PI * k * m / count;
    Complex basis = new Complex(Math.Cos(angle), -Math.Sin(angle));
    return value * basis;
}

static Complex CalculateCoefficient(Complex[] values, int k)
{
    int count = values.Length;
    Complex sum = Complex.Zero;
    for (int m = 0; m < count; m++)
        sum += CalculateTerm(values[m], k, m, count);

    return sum / count;
}

static double RestoreAnalogSignal(Complex[] coefficients, double t, double period)
{
    int count = coefficients.Length;
    double result = coefficients[0].Real;

    for (int k = 1; k < count / 2; k++)
    {
        double angle = 2 * Math.PI * k * t / period;
        result += 2 * coefficients[k].Magnitude *
            Math.Cos(angle + coefficients[k].Phase);
    }

    int half = count / 2;
    double lastAngle = 2 * Math.PI * half * t / period;
    result += coefficients[half].Real * Math.Cos(lastAngle);
    return result;
}

static Complex InverseDFT(Complex[] coefficients, int m)
{
    int count = coefficients.Length;
    Complex sum = Complex.Zero;
    for (int k = 0; k < count; k++)
    {
        double angle = 2 * Math.PI * k * m / count;
        Complex basis = new Complex(Math.Cos(angle), Math.Sin(angle));
        sum += coefficients[k] * basis;
    }
    return sum;
}

static double ReadNumber(string prompt)
{
    while (true)
    {
        Console.Write(prompt);
        string input = (Console.ReadLine() ?? "").Replace(',', '.');
        if (double.TryParse(input, NumberStyles.Float,
            CultureInfo.InvariantCulture, out double value) && double.IsFinite(value))
            return value;

        Console.WriteLine("Некоректне число. Спробуйте ще раз.");
    }
}

static string FormatComplex(Complex value)
{
    double real = Math.Abs(value.Real) < 1e-8 ? 0 : value.Real;
    double imaginary = Math.Abs(value.Imaginary) < 1e-8 ? 0 : value.Imaginary;
    string sign = imaginary < 0 ? "-" : "+";
    return $"{real:F4} {sign} {Math.Abs(imaginary):F4}j";
}
