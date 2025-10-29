#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
//-------------------------------------------STRUCTS-------------------------------------
struct DataPoints {
  double x;
  double y;
  DataPoints() = default;
  DataPoints(double x_val, double y_val) : x(x_val), y(y_val) {}
};

struct Settings {
  // Data etc .dat
  std::string DataFile;
  // Sets the baseline adjustment
  double Baseline;
  // Sets the precision of the algorithm
  double Tolerance;
  // Specificies the filter (0= none, 1 = boxcar, 2 = SG)
  uint8_t Filter;
  // Size of the Filter
  uint16_t FilterSize;
  // How many time the filter should repeat itself
  uint16_t Passes;
  // Specificies the Integration Technique (0 Newton-Cotes, 1=Romberg,
  // 2=Adaptive, 3=Quadrature)
  uint8_t Integration;
  // Outputs a file
  std::string OutputFile;
};

struct SavGolCoeffs {
  const std::vector<double> coeffs;

  static const SavGolCoeffs WINDOW_5;
  static const SavGolCoeffs WINDOW_11;
  static const SavGolCoeffs WINDOW_17;
};

struct SplineCoefficients {
  double a, b, c, d, x_start;
};

struct Peak {
  double start_x;   //(Point A)
  double end_x;     // (Point B)
  double max_x;     // Location of peak max
  double max_value; // Height of peak
  double area;
};
//--------------------------------------Constants----------------------------------------
const SavGolCoeffs SavGolCoeffs::WINDOW_5 = {
    {-3.0 / 35, 12.0 / 35, 17.0 / 35, 12.0 / 35, -3.0 / 35}};
const SavGolCoeffs SavGolCoeffs::WINDOW_11 = {
    {-36.0 / 429, 9.0 / 429, 44.0 / 429, 69.0 / 429, 84.0 / 429, 89.0 / 429,
     84.0 / 429, 69.0 / 429, 44.0 / 429, 9.0 / 429, -36.0 / 429}};

const SavGolCoeffs SavGolCoeffs::WINDOW_17 = {
    {-21.0 / 323, -6.0 / 323, 7.0 / 323, 18.0 / 323, 27.0 / 323, 34.0 / 323,
     39.0 / 323, 42.0 / 323, 43.0 / 323, 42.0 / 323, 39.0 / 323, 34.0 / 323,
     27.0 / 323, 18.0 / 323, 7.0 / 323, -6.0 / 323, -21.0 / 323}};
//--------------------------------------File
// Functions-----------------------------------

// counts the number of lines in the file
size_t Count_Lines(const char *filename) {
  std::ifstream file(filename, std::ios::binary);

  if (!file)
    return 0;

  // Creates a 64 KB constant that compiles when program runs
  constexpr size_t BUFFER_SIZE = 64 * 1024;
  std::vector<char> buffer(BUFFER_SIZE);

  size_t count = 0;

  // Basically what this does is read the file data in chunks of 64KB
  // If there isnt 64KB this statement will still run because the file might
  // have less than 64KB because of the file.gcount() > 0 returning bytes it
  // recieved
  while (file.read(buffer.data(), BUFFER_SIZE) || file.gcount() > 0) {
    size_t read = file.gcount();

    for (size_t i = 0; i < read; i++) {
      if (buffer[i] == '\n')
        count++;
    }
  }
  file.close();
  return count;
}

// Read file information
std::vector<DataPoints> FileOps(const char *filename, size_t count) {

  std::ifstream file(filename);

  if (!file)
    return {};

  std::vector<DataPoints> points;
  points.reserve(count);

  DataPoints value;

  while (file >> value.x >> value.y) {
    points.emplace_back(value.x, value.y);
  }
  file.close();
  return points;
}

// this function simples reverse the datasets so if the dataset is negative to
// positive it reverses to postive to negative
void ReverseData(std::vector<DataPoints> &points) {
  if (points.front().x < points.back().x) {

    std::reverse(points.begin(), points.end());
  }
}

void readSettings(const char *filename, Settings &settings) {

  std::ifstream file(filename);
  std::string line;
  size_t line_count = 0;
  while (std::getline(file, line)) {
    std::istringstream iss(line);
    std::string value;

    if (iss >> value) {
      switch (line_count) {
      case 0:
        settings.DataFile = value;
        break;
      case 1:
        settings.Baseline = std::stod(value);
        break;
      case 2:
        settings.Tolerance = std::stod(value);
        break;
      case 3:
        settings.Filter = std::stoi(value);
        break;
      case 4:
        settings.FilterSize = std::stoi(value);
        break;
      case 5:
        settings.Passes = std::stoi(value);
        break;
      case 6:
        settings.Integration = std::stoi(value);
        break;
      case 7:
        settings.OutputFile = value;
        break;
      }
    }
    line_count++;
  }
}

// This function is just to write the output information to a file in the output
// directory
void WriteAnalysisToFile(const std::vector<Peak> &peaks,
                         const Settings &settings, double shift_value,
                         std::chrono::milliseconds duration_ms) {
  std::string output_path = "../output/" + settings.OutputFile;
  FILE *file = fopen(output_path.c_str(), "w");

  if (!file) {
    std::cerr << "Error: Could not open output file!" << std::endl;
    return;
  }

  fprintf(file, "-=> NMR ANALYSIS <=-\n\n");

  // Program options
  fprintf(file, "Program Options\n");
  fprintf(file, "===============================\n");
  fprintf(file, "Baseline Adjustment : %.1f\n", settings.Baseline);
  fprintf(file, "Tolerance           : %.0e\n", settings.Tolerance);

  if (settings.Filter == 1) {
    fprintf(file, "Boxcar Size (Cyclic): %d\n", settings.FilterSize);
    fprintf(file, "Boxcar Passes       : %d\n", settings.Passes);
  } else if (settings.Filter == 2) {
    fprintf(file, "Savitzky-Golay Size : %d\n", settings.FilterSize);
    fprintf(file, "SG Passes           : %d\n", settings.Passes);
  }

  // Techniques
  fprintf(file, "\nTechniques\n");
  fprintf(file, "===============================\n");
  const char *method_names[] = {"Newton-Cotes", "Romberg", "Adaptive",
                                "Gauss-Legendre"};
  fprintf(file, "%s Integration\n", method_names[settings.Integration]);

  fprintf(file, "\nPlot File Data\n");
  fprintf(file, "===============================\n");
  fprintf(file, "File: %s\n", settings.DataFile.c_str());
  fprintf(file, "Plot shifted %.5f ppm for TMS calibration\n", shift_value);

  // Find minimum area
  double min_area = peaks[0].area;
  for (const auto &peak : peaks) {
    if (peak.area > 0 && peak.area < min_area) {
      min_area = peak.area;
    }
  }

  // Results table
  fprintf(
      file,
      "\nPeak\tBegin\t\t\tEnd\t\t\tLocation\t\tTop\t\t\tArea\t\t\tHydrogens\n");
  fprintf(file, "=======\t===============\t\t===============\t\t==============="
                "\t\t===============\t\t===============\t\t=========\n");

  for (size_t i = 0; i < peaks.size(); i++) {
    const Peak &p = peaks[i];
    double location = (p.start_x + p.end_x) / 2.0;
    int hydrogen_count = static_cast<int>(p.area / min_area + 0.5);

    fprintf(file, "%zu\t%.15f\t%.15f\t%.15f\t%.6f\t\t%.10e\t%d\n", i + 1,
            p.start_x, p.end_x, location, p.max_value, p.area, hydrogen_count);
  }

  fprintf(file, "\nAnalysis took %ld milliseconds\n", duration_ms.count());

  fclose(file);
}

//--------------------------------------Baseline-----------------------------------------
void BaselineAdjustment(double baseline, std::vector<DataPoints> &points,
                        double &shift_value) {

  double peak = baseline;
  int peak_index = -1;

  for (int i = 0; i < points.size(); i++) {

    if (points[i].y > baseline) {

      if (points[i].y > peak) {
        peak = points[i].y;
        peak_index = i;
      }

      // Checks if there is a 10% dip meaning the data is decreasing.
      else if ((peak_index != -1) && points[i].y < peak * 0.9) {
        break;
      }
    }
  }

  int i = 0;
  double peak_x = points[peak_index].x;
  shift_value = peak_x;

  // Hand rolls adding peak value x to every index in the vector
  // Small optimization doing 8 hand roll values
  for (; i < points.size() - 8; i += 8) {
    points[i + 0].x -= peak_x;
    points[i + 1].x -= peak_x;
    points[i + 2].x -= peak_x;
    points[i + 3].x -= peak_x;
    points[i + 4].x -= peak_x;
    points[i + 5].x -= peak_x;
    points[i + 6].x -= peak_x;
    points[i + 7].x -= peak_x;
  }

  // Catches the remainding values that are not hand rolled
  for (; i < points.size(); i++) {
    points[i].x -= peak_x;
  }
}

//--------------------------------------Filters-----------------------------------------
void BoxcarFilter(uint16_t passes, std::vector<DataPoints> &points,
                  const uint16_t window_size) {

  if (passes == 0)
    return;

  // Constants
  const int n = points.size();
  const int half_window =
      window_size / 2; // We get a clean even window size on each side
  const double inv_window =
      1.0 /
      window_size; // Nice optimzation. Instead of calculating divison which is
                   // more intensive we can just multiply the reciporical

  std::vector<double> filteredDataA(n);
  std::vector<double> filterdDataB(n);
  int j = 0;
  // Initalize buffer A with vector data
  for (; j < n - 8; j += 8) {
    filteredDataA[j + 0] = points[j].y;
    filteredDataA[j + 1] = points[j + 1].y;
    filteredDataA[j + 2] = points[j + 2].y;
    filteredDataA[j + 3] = points[j + 3].y;
    filteredDataA[j + 4] = points[j + 4].y;
    filteredDataA[j + 5] = points[j + 5].y;
    filteredDataA[j + 6] = points[j + 6].y;
    filteredDataA[j + 7] = points[j + 7].y;
  }
  for (; j < n; j++) {
    filteredDataA[j] = points[j].y;
  }

  double *curr_data = filteredDataA.data();
  double *next_data = filterdDataB.data();

  for (size_t pass = 0; pass < passes; pass++) {

    double sum = 0;
    // This handles the inital sum of index 0
    for (int i = -half_window; i <= half_window; i++) {
      sum +=
          curr_data[(i + n) % n]; // this is equivalent to n-2,n-1,n, n+1, n+2
    }
    next_data[0] = sum * inv_window; // <- Optimization here no division

    int center = 1;

    // Hand rolling the summation for a little optimzation
    for (; center <= n - 4; center += 4) {
      int remove_idx, add_idx;

      remove_idx =
          (center - half_window - 1 + n) %
          n; // this is basically removing the leftmost from previous window.
             // For instance if n-2 is the furthest this will be dropped
      add_idx = (center + half_window) %
                n; // this adds another window the the rightmost window. For
                   // instance if n+2 is the furthest to the right the
                   // additional window would be n+3
      sum += curr_data[add_idx] - curr_data[remove_idx];
      next_data[center] = sum * inv_window;

      remove_idx =
          (center + 1 - half_window - 1 + n) %
          n; // this is basically removing the leftmost from previous window.
             // For instance if n-2 is the furthest this will be dropped
      add_idx = (center + 1 + half_window) %
                n; // this adds another window the the rightmost window. For
                   // instance if n+2 is the furthest to the right the
                   // additional window would be n+3
      sum += curr_data[add_idx] - curr_data[remove_idx];
      next_data[center + 1] = sum * inv_window;

      remove_idx =
          (center + 2 - half_window - 1 + n) %
          n; // this is basically removing the leftmost from previous window.
             // For instance if n-2 is the furthest this will be dropped
      add_idx = (center + 2 + half_window) %
                n; // this adds another window the the rightmost window. For
                   // instance if n+2 is the furthest to the right the
                   // additional window would be n+3
      sum += curr_data[add_idx] - curr_data[remove_idx];
      next_data[center + 2] = sum * inv_window;

      remove_idx =
          (center + 3 - half_window - 1 + n) %
          n; // this is basically removing the leftmost from previous window.
             // For instance if n-2 is the furthest this will be dropped
      add_idx = (center + 3 + half_window) %
                n; // this adds another window the the rightmost window. For
                   // instance if n+2 is the furthest to the right the
                   // additional window would be n+3
      sum += curr_data[add_idx] - curr_data[remove_idx];
      next_data[center + 3] = sum * inv_window;
    }

    for (; center < n; center++) {
      int remove_idx =
          (center - half_window - 1 + n) %
          n; // this is basically removing the leftmost from previous window.
             // For instance if n-2 is the furthest this will be dropped
      int add_idx = (center + half_window) %
                    n; // this adds another window the the rightmost window. For
                       // instance if n+2 is the furthest to the right the
                       // additional window would be n+3
      sum += curr_data[add_idx] - curr_data[remove_idx];
      next_data[center] = sum * inv_window;
    }

    // This Swaps the buffer on the following pass
    // Nice optimzation I swap just the pointers instead of copying the entire
    // vector of data
    std::swap(curr_data, next_data);
  }
  // Just copying the filter data back over. No need to preserve the previous
  // data currently so just a little more optimzation copying than returning a
  // new vector
  int i = 0;
  for (; i <= n - 8; i += 8) {
    points[i + 0].y = curr_data[i + 0];
    points[i + 1].y = curr_data[i + 1];
    points[i + 2].y = curr_data[i + 2];
    points[i + 3].y = curr_data[i + 3];
    points[i + 4].y = curr_data[i + 4];
    points[i + 5].y = curr_data[i + 5];
    points[i + 6].y = curr_data[i + 6];
    points[i + 7].y = curr_data[i + 7];
  }

  for (; i < n; i++) {
    points[i].y = curr_data[i];
  }
}

template <int WINDOW_SIZE>
void SavGol_Filter(std::vector<DataPoints> &points, const SavGolCoeffs &coeffs,
                   uint16_t passes) {
  if (passes == 0)
    return;

  const int n = points.size();
  const int half_window = WINDOW_SIZE / 2;
  const double *coeff_ptr = coeffs.coeffs.data();

  std::vector<double> filteredDataA(n);
  std::vector<double> filteredDataB(n);

  int j = 0;
  // Initalize buffer A with vector data
  for (; j < n - 8; j += 8) {
    filteredDataA[j + 0] = points[j].y;
    filteredDataA[j + 1] = points[j + 1].y;
    filteredDataA[j + 2] = points[j + 2].y;
    filteredDataA[j + 3] = points[j + 3].y;
    filteredDataA[j + 4] = points[j + 4].y;
    filteredDataA[j + 5] = points[j + 5].y;
    filteredDataA[j + 6] = points[j + 6].y;
    filteredDataA[j + 7] = points[j + 7].y;
  }
  for (; j < n; j++) {
    filteredDataA[j] = points[j].y;
  }

  double *curr_data = filteredDataA.data();
  double *next_data = filteredDataB.data();

  for (size_t pass = 0; pass < passes; pass++) {
    int center = 0;

    for (; center <= n - 4; center += 4) {
      for (int unroll = 0; unroll < 4; unroll++) {
        int curr_center = center + unroll;
        double sum = 0.0;

        // Add constexpr if supported
        if constexpr (WINDOW_SIZE == 5) {
          int idx0 = (curr_center - 2 + n) % n;
          int idx1 = (curr_center - 1 + n) % n;
          int idx2 = curr_center;
          int idx3 = (curr_center + 1) % n;
          int idx4 = (curr_center + 2) % n;

          sum = coeff_ptr[0] * curr_data[idx0] +
                coeff_ptr[1] * curr_data[idx1] +
                coeff_ptr[2] * curr_data[idx2] +
                coeff_ptr[3] * curr_data[idx3] + coeff_ptr[4] * curr_data[idx4];
        } else {
          for (int i = 0; i < WINDOW_SIZE; i++) {
            int idx = (curr_center - half_window + i + n) % n;
            sum += coeff_ptr[i] * curr_data[idx];
          }
        }
        next_data[curr_center] = sum;
      }
    }

    for (; center < n; center++) {
      double sum = 0.0;

      // Add constexpr if supported
      if constexpr (WINDOW_SIZE == 5) {
        int idx0 = (center - 2 + n) % n;
        int idx1 = (center - 1 + n) % n;
        int idx2 = center;
        int idx3 = (center + 1) % n;
        int idx4 = (center + 2) % n;

        sum = coeff_ptr[0] * curr_data[idx0] + coeff_ptr[1] * curr_data[idx1] +
              coeff_ptr[2] * curr_data[idx2] + coeff_ptr[3] * curr_data[idx3] +
              coeff_ptr[4] * curr_data[idx4];
      } else {
        for (int i = 0; i < WINDOW_SIZE; i++) {
          int idx = (center - half_window + i + n) % n;
          sum += coeff_ptr[i] * curr_data[idx];
        }
      }

      next_data[center] = sum;
    }
    std::swap(curr_data, next_data);
  }

  int i = 0;
  for (; i <= n - 8; i += 8) {
    points[i].y = curr_data[i];
    points[i + 1].y = curr_data[i + 1];
    points[i + 2].y = curr_data[i + 2];
    points[i + 3].y = curr_data[i + 3];
    points[i + 4].y = curr_data[i + 4];
    points[i + 5].y = curr_data[i + 5];
    points[i + 6].y = curr_data[i + 6];
    points[i + 7].y = curr_data[i + 7];
  }
  for (; i < n; i++) {
    points[i].y = curr_data[i];
  }
}

//----------------------------------Natural
//Spline--------------------------------------

// Using the M values computes the a,b,c,d coefficients for each cubic
// polynomial segment
std::vector<SplineCoefficients>
Calculate_Coefficients(const std::vector<DataPoints> &points,
                       const std::vector<double> &M) {

  int n = points.size() - 1;
  std::vector<SplineCoefficients> coeffs(n);

  // For each interval i
  for (int i = 0; i < n; i++) {
    double h_i = points[i + 1].x - points[i].x;

    // Formula 1: a_i = y_i
    coeffs[i].a = points[i].y;

    // Formula 2: b_i = (y_{i+1} - y_i)/h_i - h_i/6 * (M_{i+1} + 2*M_i)
    double dy = points[i + 1].y - points[i].y;
    coeffs[i].b = dy / h_i - h_i / 6.0 * (M[i + 1] + 2.0 * M[i]);

    // Formula 3: c_i = M_i / 2
    coeffs[i].c = M[i] / 2.0;

    // Formula 4: d_i = (M_{i+1} - M_i) / (6*h_i)
    coeffs[i].d = (M[i + 1] - M[i]) / (6.0 * h_i);

    // Store starting x for this interval
    coeffs[i].x_start = points[i].x;
  }

  return coeffs;
}

// Solves a system of equations
std::vector<double> Thomas_Algorithm(const std::vector<double> &diagonal,
                                     const std::vector<double> &upper,
                                     const std::vector<double> &lower,
                                     const std::vector<double> &rhs) {
  int n = diagonal.size();

  // Forward elimination
  std::vector<double> c_prime(n);
  std::vector<double> d_prime(n);

  c_prime[0] = upper[0] / diagonal[0];
  d_prime[0] = rhs[0] / diagonal[0];

  for (int i = 1; i < n; i++) {
    double denom = diagonal[i] - lower[i - 1] * c_prime[i - 1];

    if (i < n - 1) {
      c_prime[i] = upper[i] / denom;
    }

    d_prime[i] = (rhs[i] - lower[i - 1] * d_prime[i - 1]) / denom;
  }

  // Back substitution
  std::vector<double> x(n);
  x[n - 1] = d_prime[n - 1];

  for (int i = n - 2; i >= 0; i--) {
    x[i] = d_prime[i] - c_prime[i] * x[i + 1];
  }

  return x;
}

// Calculates the second Derivative at each point
std::vector<double> M_values(const std::vector<DataPoints> &points) {
  size_t intersections = points.size() - 1; // Number of intervals

  // Calculate h values. h = x_{n+1} - x_{n}
  std::vector<double> h(intersections);

  for (int i = 0; i < h.size(); i++) {
    h[i] = points[i + 1].x - points[i].x;
  }

  // Set up system
  // Solve for M[1], M[2], ... M[n - 1]
  // Edges equal zero M[0] = 0 M[n] = 0.0
  int NumOfMs = intersections - 1;
  std::vector<double> diagonal(NumOfMs); // Main diagonal
  std::vector<double> upper(NumOfMs);    // Upper diagonal
  std::vector<double> lower(NumOfMs);    // Lower diagonal
  std::vector<double> rhs(NumOfMs);      // Right hand side

  // Fill in the system
  for (int i = 0; i < NumOfMs; i++) {
    int idx = i + 1;

    // Main diagonal: 2(h[i -1] + h[i])
    diagonal[i] = 2.0 * (h[idx - 1] + h[idx]);

    // Upper diagonal: h[i]
    if (i < NumOfMs - 1) {
      upper[i] = h[idx];
    }

    // Lower diagonal: h[i -1]
    if (i > 0) {
      lower[i - 1] = h[idx - 1];
    }

    // Right Hand side
    double term1 = (points[idx + 1].y - points[idx].y) / h[idx];
    double term2 = (points[idx].y - points[idx - 1].y) / h[idx - 1];
    rhs[i] = 6.0 * (term1 - term2);
  }

  // Solve the system of euation using Thomas algorithm
  std::vector<double> M_interior =
      Thomas_Algorithm(diagonal, upper, lower, rhs);

  std::vector<double> M(intersections + 1);
  M[0] = 0.0;
  for (int i = 0; i < NumOfMs; i++) {
    M[i + 1] = M_interior[i];
  }
  M[intersections] = 0.0;

  return M;
}
// Evaluates smooth curve at any x position
double evaluate_spline(double x, const std::vector<DataPoints> &points,
                       const std::vector<SplineCoefficients> &coeffs) {

  // Step 1: Find which interval x is in
  int interval = -1;

  for (int i = 0; i < coeffs.size(); i++) {
    // Handle both ascending and descending x-values
    double x_min = std::min(points[i].x, points[i + 1].x);
    double x_max = std::max(points[i].x, points[i + 1].x);

    if (x >= x_min && x <= x_max) {
      interval = i;
      break;
    }
  }

  // Handle edge cases
  if (interval == -1) {
    if (points[0].x > points[1].x) {
      // Descending order
      if (x > points[0].x) {
        interval = 0; // Extrapolate using first interval
      } else {
        interval = coeffs.size() - 1; // Extrapolate using last interval
      }
    } else {
      // Ascending order
      if (x < points[0].x) {
        interval = 0; // Extrapolate using first interval
      } else {
        interval = coeffs.size() - 1; // Extrapolate using last interval
      }
    }
  }

  // Step 2: Get the coefficients for this interval
  double a = coeffs[interval].a;
  double b = coeffs[interval].b;
  double c = coeffs[interval].c;
  double d = coeffs[interval].d;
  double x_start = coeffs[interval].x_start;

  // Step 3: Evaluate the cubic polynomial
  // S_i(x) = a + b*(x-x_i) + c*(x-x_i)^2 + d*(x-x_i)^3
  double dx = x - x_start;
  double dx2 = dx * dx;
  double dx3 = dx2 * dx;

  double result = a + b * dx + c * dx2 + d * dx3;

  return result;
}

//-----------------------------------Peak
//Finding---------------------------------------
double Baseline_Crossing(double x1, double x2, double baseline,
                         const std::vector<DataPoints> &points,
                         const std::vector<SplineCoefficients> &coeffs,
                         double tolerance) {

  double left = x1;
  double right = x2;

  // Bisection Algo
  while (right - left > tolerance) {
    double mid = (left + right) / 2;

    double mid_y = evaluate_spline(mid, points, coeffs) - baseline;
    double left_y = evaluate_spline(left, points, coeffs) - baseline;

    if (mid_y * left_y < 0) {
      right = mid;
    } else {
      left = mid;
    }
  }

  return (left + right) / 2.0;
}

std::vector<Peak> Finding_Peak(const std::vector<DataPoints> &points,
                               const std::vector<SplineCoefficients> &coeffs,
                               double baseline, double tolerance) {

  std::vector<Peak> peaks;
  bool in_peak = false;
  Peak curr_peak;

  for (size_t i = 0; i < points.size() - 1; i++) {
    double curr_y = evaluate_spline(points[i].x, points, coeffs);
    double next_y = evaluate_spline(points[i + 1].x, points, coeffs);

    // Checking if I crossed baseline
    bool curr_above = curr_y > baseline;
    bool next_above = next_y > baseline;

    if (!in_peak && curr_above) {
      // Start of new peak
      in_peak = true;
      // std::cout << "Peak START at i=" << i << " x=" << points[i].x <<
      // std::endl;  // DEBUG

      // Find crossing point
      if (i > 0) {
        curr_peak.start_x = Baseline_Crossing(
            points[i - 1].x, points[i].x, baseline, points, coeffs, tolerance);
        // std::cout << "  Start crossing at x=" << curr_peak.start_x <<
        // std::endl;
      } else {
        curr_peak.start_x = points[i].x;
        // std::cout << "  Using first point as start" << std::endl;
      }

      curr_peak.max_x = points[i].x;
      curr_peak.max_value = curr_y;

    } else if (in_peak && !next_above && curr_above) {
      // End of peak
      // std::cout << "Peak END at i=" << i << " x=" << points[i].x
      //  << " curr_y=" << curr_y << " next_y=" << next_y << std::endl;

      curr_peak.end_x = Baseline_Crossing(points[i].x, points[i + 1].x,
                                          baseline, points, coeffs, tolerance);

      // std::cout << "  End crossing at x=" << curr_peak.end_x << std::endl;
      // std::cout << "  Peak max: x=" << curr_peak.max_x << " value=" <<
      // curr_peak.max_value << std::endl;

      peaks.push_back(curr_peak);
      in_peak = false;

    } else if (in_peak && curr_above) {
      // Inside a peak - tracking maximum

      if (curr_y > curr_peak.max_value) {
        curr_peak.max_x = points[i].x;
        curr_peak.max_value = curr_y;
      }
    }
  }

  if (in_peak) {
    std::cout << "\n!!! BUG FOUND: Loop ended while still in_peak !!!"
              << std::endl;
    std::cout << "Peak should have closed but didn't." << std::endl;
    std::cout << "Adding peak manually with end at last point." << std::endl;
    curr_peak.end_x = points.back().x;
    peaks.push_back(curr_peak);
  }

  return peaks;
}

//------------------------------------Integration---------------------------------------
template <typename Func>
double Simpson_Composite(const Func &f, double a, double b, int n) {
  if (n % 2 != 0)
    n++;
  if (n < 2)
    n = 2;

  double h = (b - a) / n;
  double h_over_3 = h / 3.0;
  double sum = f(a) + f(b);

  for (int i = 1; i < n; i++) {
    double x = a + i * h;
    sum += (i % 2 == 1) ? 4.0 * f(x) : 2.0 * f(x);
  }

  return h_over_3 * sum;
}

void Newton_Cotes(std::vector<Peak> &peaks,
                  const std::vector<DataPoints> &points,
                  const std::vector<SplineCoefficients> &coeffs,
                  double baseline) {
  std::cout << "\n=== Newton-Cotes Integration ===" << std::endl;
  const int n = 500;

  for (size_t i = 0; i < peaks.size(); i++) {
    Peak &peak = peaks[i];
    double a = std::min(peak.start_x, peak.end_x);
    double b = std::max(peak.start_x, peak.end_x);

    auto adjusted_func = [&](double x) {
      return evaluate_spline(x, points, coeffs) - baseline;
    };

    peak.area = Simpson_Composite(adjusted_func, a, b, n);
    // std::cout << "Peak " << (i + 1) << ": Area = " << peak.area << " [" << a
    //          << " to " << b << "]" << std::endl;
  }
}

void Romberg(std::vector<Peak> &peaks, const std::vector<DataPoints> &points,
             const std::vector<SplineCoefficients> &coeffs, double baseline,
             double tolerance, int max_order = 7) {

  std::cout << "\n=== Romberg Integration ===" << std::endl;

  for (size_t peak_idx = 0; peak_idx < peaks.size(); peak_idx++) {
    Peak &peak = peaks[peak_idx];
    double a = std::min(peak.start_x, peak.end_x);
    double b = std::max(peak.start_x, peak.end_x);
    double h = b - a;

    auto f = [&](double x) {
      return evaluate_spline(x, points, coeffs) - baseline;
    };

    std::vector<std::vector<double>> R(max_order,
                                       std::vector<double>(max_order, 0.0));
    R[0][0] = 0.5 * h * (f(a) + f(b));

    int n = 1;
    for (int i = 1; i < max_order; i++) {
      n *= 2;
      h *= 0.5;

      double sum_midpoints = 0.0;
      for (int k = 1; k <= n / 2; k++) {
        sum_midpoints += f(a + (2 * k - 1) * h);
      }

      R[i][0] = 0.5 * R[i - 1][0] + h * sum_midpoints;

      int power_of_4 = 1;
      for (int j = 1; j <= i; j++) {
        power_of_4 *= 4;
        R[i][j] =
            R[i][j - 1] + (R[i][j - 1] - R[i - 1][j - 1]) / (power_of_4 - 1);
      }

      if (i > 1 && std::abs(R[i][i] - R[i - 1][i - 1]) < tolerance) {
        peak.area = R[i][i];
        // std::cout << "Peak " << (peak_idx + 1) << ": Area = " << peak.area
        //         << " (order " << i << ")" << std::endl;
        goto next_peak;
      }
    }
    peak.area = R[max_order - 1][max_order - 1];
    // std::cout << "Peak " << (peak_idx + 1) << ": Area = " << peak.area
    //         << std::endl;
  next_peak:;
  }
}

template <typename Func>
double adaptive_simpson_recursive(const Func &f, double a, double b,
                                  double tolerance, double S_ab, double fa,
                                  double fc, double fb, int depth) {

  const int MAX_DEPTH = 50;
  if (depth > MAX_DEPTH)
    return S_ab;

  double c = (a + b) / 2.0;
  double d = (a + c) / 2.0;
  double e = (c + b) / 2.0;
  double fd = f(d);
  double fe = f(e);
  double h = (b - a) / 2.0;

  double S_ac = (h / 6.0) * (fa + 4 * fd + fc);
  double S_cb = (h / 6.0) * (fc + 4 * fe + fb);
  double S_sum = S_ac + S_cb;
  double error = std::abs(S_sum - S_ab) / 15.0;

  if (error < tolerance) {
    return S_sum + (S_sum - S_ab) / 15.0;
  } else {
    double left = adaptive_simpson_recursive(f, a, c, tolerance / 2.0, S_ac, fa,
                                             fd, fc, depth + 1);
    double right = adaptive_simpson_recursive(f, c, b, tolerance / 2.0, S_cb,
                                              fc, fe, fb, depth + 1);
    return left + right;
  }
}

void Adaptive(std::vector<Peak> &peaks, const std::vector<DataPoints> &points,
              const std::vector<SplineCoefficients> &coeffs, double baseline,
              double tolerance) {
  std::cout << "\n=== Adaptive Integration ===" << std::endl;
  for (size_t peak_idx = 0; peak_idx < peaks.size(); peak_idx++) {
    Peak &peak = peaks[peak_idx];
    double a = std::min(peak.start_x, peak.end_x);
    double b = std::max(peak.start_x, peak.end_x);
    double c = (b + a) / 2.0;

    auto f = [&](double x) {
      return evaluate_spline(x, points, coeffs) - baseline;
    };

    double fa = f(a);
    double fc = f(c);
    double fb = f(b);
    double h = (b - a) / 2.0;
    double S_ab = (h / 3.0) * (fa + fc * 4 + fb);

    peak.area =
        adaptive_simpson_recursive(f, a, b, tolerance, S_ab, fa, fc, fb, 0);

    // std::cout << "Peak " << (peak_idx + 1) << ": Area = " << peak.area
    //         << std::endl;
  }
}

void Quadrature(std::vector<Peak> &peaks, const std::vector<DataPoints> &points,
                const std::vector<SplineCoefficients> &coeffs,
                double baseline) {

  std::cout << "\n=== Gauss-Legendre Integration ===" << std::endl;

  const int N = 64;
  const double nodes[N] = {
      -0.9993050417357722, -0.9963401167719553, -0.9910133714767443,
      -0.9833362538846260, -0.9733268277899110, -0.9610087996520538,
      -0.9464113748584028, -0.9295691721319396, -0.9105221370785028,
      -0.8893154459951141, -0.8659993981540928, -0.8406292962525803,
      -0.8132653151227975, -0.7839723589433414, -0.7528199072605319,
      -0.7198818501716108, -0.6852363130542333, -0.6489654712546573,
      -0.6111553551723933, -0.5718956462026340, -0.5312794640198946,
      -0.4894031457070530, -0.4463660172534641, -0.4022701579639916,
      -0.3572201583376681, -0.3113228719902110, -0.2646871622087674,
      -0.2174236437400071, -0.1696444204239928, -0.1214628192961205,
      -0.0729931217877990, -0.0243502926634244, 0.0243502926634244,
      0.0729931217877990,  0.1214628192961205,  0.1696444204239928,
      0.2174236437400071,  0.2646871622087674,  0.3113228719902110,
      0.3572201583376681,  0.4022701579639916,  0.4463660172534641,
      0.4894031457070530,  0.5312794640198946,  0.5718956462026340,
      0.6111553551723933,  0.6489654712546573,  0.6852363130542333,
      0.7198818501716108,  0.7528199072605319,  0.7839723589433414,
      0.8132653151227975,  0.8406292962525803,  0.8659993981540928,
      0.8893154459951141,  0.9105221370785028,  0.9295691721319396,
      0.9464113748584028,  0.9610087996520538,  0.9733268277899110,
      0.9833362538846260,  0.9910133714767443,  0.9963401167719553,
      0.9993050417357722};

  const double weights[N] = {
      0.0017832807216963, 0.0041470332605624, 0.0065044579689784,
      0.0088467598263449, 0.0111681394601276, 0.0134630478967178,
      0.0157260304760245, 0.0179517157756972, 0.0201348231535302,
      0.0222701738083832, 0.0243527025687108, 0.0263774697150547,
      0.0283396726142595, 0.0302346570724025, 0.0320579283548515,
      0.0338051618371416, 0.0354722132568824, 0.0370551285402401,
      0.0385501531786156, 0.0399537411327203, 0.0412625632426235,
      0.0424735151236536, 0.0435837245293235, 0.0445905581637565,
      0.0454916279274181, 0.0462847965813144, 0.0469681828162100,
      0.0475401657148303, 0.0479993885964583, 0.0483447622348029,
      0.0485754674415034, 0.0486909570091397, 0.0486909570091397,
      0.0485754674415034, 0.0483447622348029, 0.0479993885964583,
      0.0475401657148303, 0.0469681828162100, 0.0462847965813144,
      0.0454916279274181, 0.0445905581637565, 0.0435837245293235,
      0.0424735151236536, 0.0412625632426235, 0.0399537411327203,
      0.0385501531786156, 0.0370551285402401, 0.0354722132568824,
      0.0338051618371416, 0.0320579283548515, 0.0302346570724025,
      0.0283396726142595, 0.0263774697150547, 0.0243527025687108,
      0.0222701738083832, 0.0201348231535302, 0.0179517157756972,
      0.0157260304760245, 0.0134630478967178, 0.0111681394601276,
      0.0088467598263449, 0.0065044579689784, 0.0041470332605624,
      0.0017832807216963};

  for (size_t i = 0; i < peaks.size(); i++) {

    Peak &peak = peaks[i];

    double a = std::min(peak.start_x, peak.end_x);
    double b = std::max(peak.start_x, peak.end_x);

    // Converts from [-1, 1] to [a,b]
    double midpoint = (b + a) / 2.0;
    double half_width = (b - a) / 2.0;

    // Gauss-Legendre Quadrature
    double sum = 0.0;
    for (int j = 0; j < N; j++) {
      // Transform node from [-1,1] to [a,b]
      double x = midpoint + half_width * nodes[j];
      double f = evaluate_spline(x, points, coeffs) - baseline;
      sum += weights[j] * f;
    }

    peak.area = half_width * sum;
    // std::cout << "Peak " << (i + 1) << ": Area = " << peak.area << std::endl;
  }
}
//---------------------------------------------------------------------------------------
int main() {
  auto start = std::chrono::high_resolution_clock::now();

  Settings settings;
  readSettings("../settings/nmr.in", settings);

  // Grabs the number of lines in the file
  size_t count =
      Count_Lines((std::string("../data/") + settings.DataFile.c_str())
                      .c_str()); // settings.DataFile.c_str()

  // Grabs the x and y values and puts it inside this vector of structs
  auto points =
      FileOps((std::string("../data/") + settings.DataFile.c_str()).c_str(),
              count); // settings.DataFile.c_str();

  double shift_value = 0;
  // Reverses the data to positive to negative just in case its negative to
  // positive
  ReverseData(points);

  // This will set the baseline for the data and shift it accordingly
  BaselineAdjustment(settings.Baseline, points, shift_value);

  // Make sure to add if statement for checking the which filter
  // This will filter the data
  switch (settings.Filter) {
  case 0:
    break;
  case 1:
    BoxcarFilter(settings.Passes, points, settings.FilterSize);
    break;
  case 2:
    if (settings.FilterSize == 5) {
      SavGol_Filter<5>(points, SavGolCoeffs::WINDOW_5, settings.Passes);
    } else if (settings.FilterSize == 11) {
      SavGol_Filter<11>(points, SavGolCoeffs::WINDOW_11, settings.Passes);
    } else {
      SavGol_Filter<17>(points, SavGolCoeffs::WINDOW_17, settings.Passes);
    }
    break;
  default:
    std::cerr << "Invalid Filtering Method." << std::endl;
    return 1;
  }

  // Calculating the second Derivative
  std::vector<double> M = M_values(points);

  // Calculate spline coefficients
  std::vector<SplineCoefficients> coeffs = Calculate_Coefficients(points, M);

  std::vector<Peak> peaks =
      Finding_Peak(points, coeffs, settings.Baseline, settings.Tolerance);

  switch (settings.Integration) {
  case 0:
    Newton_Cotes(peaks, points, coeffs, settings.Baseline);
    break;
  case 1:
    Romberg(peaks, points, coeffs, settings.Baseline, settings.Tolerance);
    break;
  case 2:
    Adaptive(peaks, points, coeffs, settings.Baseline, settings.Tolerance);
    break;
  case 3:
    Quadrature(peaks, points, coeffs, settings.Baseline);
    break;
  default:
    std::cerr << "Invalid Filtering Method." << std::endl;
    return 1;
  }

  std::cout << "\n-=> NMR ANALYSIS <=-" << std::endl;

  // Program options
  std::cout << "\nProgram Options" << std::endl;
  std::cout << "===============================" << std::endl;
  std::cout << "Baseline Adjustment : " << settings.Baseline << std::endl;
  std::cout << "Tolerance           : " << settings.Tolerance << std::endl;

  if (settings.Filter == 1) {
    std::cout << "Boxcar Size (Cyclic): " << settings.FilterSize << std::endl;
    std::cout << "Boxcar Passes       : " << settings.Passes << std::endl;
  } else if (settings.Filter == 2) {
    std::cout << "Savitzky-Golay Size : " << settings.FilterSize << std::endl;
    std::cout << "SG Passes           : " << settings.Passes << std::endl;
  }

  // Techniques
  std::cout << "\nTechniques" << std::endl;
  std::cout << "===============================" << std::endl;
  const char *method_names[] = {"Newton-Cotes", "Romberg", "Adaptive",
                                "Gauss-Legendre"};
  std::cout << method_names[settings.Integration] << " Integration"
            << std::endl;

  // File Data
  std::cout << "\nPlot File Data" << std::endl;
  std::cout << "===============================" << std::endl;
  std::cout << "File: " << settings.DataFile << std::endl;
  std::cout << "Plot shifted " << shift_value
            << " ppm  for TMS  calibration \n\n\n";

  // Find minimum area
  double min_area = peaks[0].area;
  for (const auto &peak : peaks) {
    if (peak.area > 0 && peak.area < min_area) {
      min_area = peak.area;
    }
  }

  // Results table
  std::cout
      << "\nPeak\tBegin\t\t\tEnd\t\t\tLocation\t\tTop\t\t\tArea\t\t\tHydrogens"
      << std::endl;
  std::cout << "=======\t===============\t\t===============\t\t==============="
               "\t\t===============\t\t===============\t\t========="
            << std::endl;

  for (size_t i = 0; i < peaks.size(); i++) {
    const Peak &p = peaks[i];
    double location = (p.start_x + p.end_x) / 2.0;
    int hydrogen_count = static_cast<int>(p.area / min_area + 0.5);

    printf("%zu\t%.15f\t%.15f\t%.15f\t%.6f\t\t%.10e\t%d\n", i + 1, p.start_x,
           p.end_x, location, p.max_value, p.area, hydrogen_count);
  }

  auto end = std::chrono::high_resolution_clock::now();

  auto duration =
      std::chrono::duration_cast<std::chrono::milliseconds>(end - start);

  std::cout << "\nAnalysis took " << duration.count() << " milliseconds"
            << std::endl;

  WriteAnalysisToFile(peaks, settings, shift_value, duration);
  return 0;
}
