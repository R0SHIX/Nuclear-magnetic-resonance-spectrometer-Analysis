## Table of Contents
1. [User Guide](#user-guide)
2. [Overview](#overview)
3.  [What is NMR Spectroscopy?](#what-is-nmr-spectroscopy)
4. [Program Architecture](#program-architecture)
5. [Data Structures](#data-structures)
6. [Program Architecture](#program-architecture)
7. [Function Documentation](#function-documentation)
	- [File Operations](#file-operations)
	- [Baseline Adjustment](#baseline-adjustment)
	- [Filtering Functions](#filtering-functions)
	- [Cubic Spline Functions](#cubic-spline-functions)
	- [Peak Detection](#peak-detection)
	- [Integration Methods](#integration-methods)
8. [Numerical Integration Comparison](#numerical-integration-comparison)

---
## User Guide
**File Locations:** Before running code make sure you put specified settings file into the **settings** directory. Also make sure the file is named **nmr.in**. This is the only settings filename that is applicable.  Next make sure you place **ANY** data files being ran inside of the **data** directory. If the specified data you want to be analyzed is not in the data file it will not be able to find the file. Once you run the program the output file will be located in the directory **output**.

**Visualization:**
```bash
📁 nmr-analysis/
├── 📂 src/
│   ├── 🔧 main.cpp              <- Main program code
│   └── 🔧 ./nmr_analysis        <-- Executable 
├── 📂 data/
│   ├── 📊 data.dat              <-- Data File
├── 📂 output/
│   └── 📝 analysis.txt          <-- Output File Once Program Runs
├── 📂 settings/
|	└── ⚙️  nmr.in               <-- Settings File         
├── 📖 NMR.pdf
└── 📖 README.md                 <-- README
```


**Code Execution:** Inside the **src** directory you will find a file named **main.cpp** to run the program successful you can run the following commands.

**Simple IF you have cpp 17+**
```bash 
g++ main.cpp
./a.out
```

**Force compiler with optimization (RECOMMENDED FOR FAST RUN TIMES)**
```
g++ -std=c++17 -O3 main.cpp -o nmr_analysis
./nmr_analysis
```

---
## Overview
This program analyzes Nuclear Magnetic Resonance (NMR) spectroscopy data by:
1. Reading discrete spectral data points
2. Applying noise-reduction filters (Boxcar or Savitzky-Golay)
3. Fitting natural cubic splines to the filtered data
4. Identifying peaks in the spectrum
5. Computing peak areas using various numerical integration techniques
6. Determining the number of hydrogen atoms represented by each peak
---

## What is NMR Spectroscopy?
Nuclear Magnetic Resonance spectroscopy is an analytical technique used to determine the structure of organic molecules. When placed in a magnetic field, certain atomic nuclei specifically absorb and re-emit electromagnetic radiation at characteristic frequencies.

**Key Information:**
- **Peak:** Each peak represents protons (hydrogen atoms) in specific chemical environment.
- **Peak Area:** Proportional to the number of hydrogen atoms causing that peak
- **TMS (Tetramethylsilane):** A reference compound used for calibration, set to 0.0ppm
- **Baseline:** The "noise floor" of the spectrum below which signals are not considered peaks

---
## Program Architecture

```mermaid
graph TD
    Start([main]) --> Settings[readSettings]
    Settings --> Count[Count_Lines]
    Count --> FileOps[FileOps - Read Data]
    
    FileOps --> Rev[ReverseData]
    Rev --> Baseline[BaselineAdjustment]
    
    Baseline --> FilterCheck{Filter Type?}
    FilterCheck -->|Boxcar| BoxcarFunc[BoxcarFilter]
    FilterCheck -->|SG| SGFunc[SavGol_Filter]
    FilterCheck -->|None| Spline
    
    BoxcarFunc --> Spline[M_values]
    SGFunc --> Spline
    
    Spline --> Thomas[Thomas_Algorithm]
    Thomas --> Coeffs[Calculate_Coefficients]
    
    Coeffs --> FindPeaks[Finding_Peak]
    FindPeaks --> Bisect[Baseline_Crossing]
    Bisect --> Eval[evaluate_spline]
    
    Eval --> IntegCheck{Integration Method?}
    IntegCheck -->|NC| NC[Newton_Cotes]
    IntegCheck -->|Rom| Rom[Romberg]
    IntegCheck -->|Adap| Adap[Adaptive]
    IntegCheck -->|Quad| Quad[Quadrature]
    
    NC --> Output[Display & Write Results]
    Rom --> Output
    Adap --> Output
    Quad --> Output
    
    Output --> End([Program End])
    
    style Start fill:#90EE90
    style End fill:#FFB6C1
    style FilterCheck fill:#87CEEB
    style IntegCheck fill:#87CEEB

```

---

## Data Structures

`struct DataPoints`
Stores x-y coordinate pairs representing spectral data.
```cpp
struct Datapoints{
	double x;
	double y;
};
```
**Purpose:** Fundamental data unit for storing each point in the NMR spectrum.

---

`struct Settings`
Contains all user-configurable program parameters read from `nmr.in`.

```cpp
struct Settings{
	std::string DataFile; // Input Data File
	double Baseline;      // Baseline threshold value
	double Tolerance;     // Numerical Precision
	uint8_t Filter;       // Filter type (0=None, 1=boxcar, 2=SG)
	uint16_t FilterSize;  // Filtering Window
	uint16_t Passes;      // Filter iterations
	uint8_t INtegration;  // Integration Type
	std::string OutputFile// Output Filename 
};
```
**Purpose:** Centralized configuration for the entire analysis pipeline.

---

`struct SavGolCoeffs`
Pre-computed coefficients for Savitzky-Golay filters.
```cpp
struct SavGolCoeffs { 
const std::vector<double> coeffs; 
static const SavGolCoeffs WINDOW_5; // 5-point filter 
static const SavGolCoeffs WINDOW_11; // 11-point filter 
static const SavGolCoeffs WINDOW_17; // 17-point filter };
```
**Purpose:** Stores mathematically-derived convolution coefficients for polynomial smoothing.

---

`struct SplineCoefficients`
Coefficients for one cubic polynomial segment.
```cpp
struct SplineCoefficients { 
double a, b, c, d; // Cubic polynomial coefficients 
double x_start; // Starting x-coordinate of interval 
};
```

**Purpose:** Each segment of the piece-wise cubic spline is defined by:
$S_{i}(x)=a + b(x-x_{i})+c(x-x_{i})^{2} +d(x-x_{i})^{3}$

---

`struct Peak`
Characterizes one detected peak in the spectrum.
```cpp
struct Peak { 
double start_x; // Left baseline crossing (Point A) 
double end_x; // Right baseline crossing (Point B) 
double max_x; // x-location of peak maximum 
double max_value; // Height at maximum 
double area; // Integrated area under peak };
```
**Purpose:** Stores all relevant information about a detected spectral peak.

---
## Function Documentation 

### File Operations
```cpp 
size_t Count_Lines(const char *filename)
```
**Purpose:** Efficiently counts teh number of lines in a file using buffered reading.

**Algorithm:**
1. Opens file in binary mode
2. Reads file in 64KB chunks for efficiency
3. Counts newline characters

**Parameters:**
- `filename`: Path to the file to count 

**Returns:** Number of lines in the file (size_t)

**Performance Optimization:** Uses large buffer (64KB) to minimize disk I/O operations.

---

```cpp
std::vector<DataPoints> FileOps(const char *filename, size_t count)
```

**Purpose:** Reads x-y data pairs from a file into memory. 

**Algorithm:**
1. Pre-allocates vector with known size (optimization)
2. Reads pairs of doubles (x,y) from each line
3. Creates DataPoints Objects efficiently using emplace_back

**Parameters:**
- `filename`: Path to data file
- `count`: Number of expected data points (for pre-allocation)

**Returns:** Vector of DataPoints containing all spectral data

**Error Handling:** Return empty vector if file cannot be opened.

---

```cpp
void ReverseData(std::vector<DataPoints> &points)
```

**Purpose:** Ensures data is ordered from positive to negative x-values (right to left on spectrum).

**Algorithm:**
1. Checks if first point's x is less than last point's x
2. If so, reverses the entire vector using std::reverse()

**Parameters:**
- `points`: Reference to data vector (modified in-place)

**Why This Matters:** NMR data can be stored in either direction. The program expects data ordered from (positive to negative x)

---

```cpp 
void readSettings(const char *filename, Settings &settings)
```

**Purpose:** Parses the `nmr.in` configuration file line-by-line.

**Algorithm:**
1. Reads file one line at a time
2. Uses line position to determine which setting to parse
3. Converts strings to appropriate types

**Parameters:**
- `filename`: Path to settings file (typically "nmr.in")
- `settings`: Reference to Settings struct (populated by function)

**File Format (nmr.in):**
```txt
butylene.dat    # Line 0: DataFile
10.0            # Line 1: Baseline
1e-8            # Line 2: Tolerance
1               # Line 3: Filter type
9               # Line 4: FilterSize
10              # Line 5: Passes
0               # Line 6: Integration method
analysis.txt    # Line 7: OutputFile
```

---

### Baseline Adjustment
```cpp
void BaselineAdjustment (double baseline, std::vector<DataPoints> &points, double &shift_value)
```

**Purpose:**  Finds the TMS peak and shifts all x-values so TMS appears at $x = 0.0$ .

**Algorithm:**
1. **Find TMS Peak:** Scan from left (positive x) looking for first peak above baseline
2. **Track Maximum:** Find the highest point in this peak
3. **Detect Peak End:** Stop when signal drops below 90% of peak height
4. **Shift All Data:** Subtract TMS x-coordinate from every data point.'

**Parameters:**
- `baseline`: Threshold value for peak detection
- `points`: Data vector (modified in-place)
- `shift_value`: Output parameter storing the shift applied

**Hand-Rolled Optimization:** Processes data in blocks of 8 for vectorization efficiency.

**Why This Matters:** TMS is the universal reference in NMR. Setting it to 0.0 allows standardized shift reporting.

---

### Filtering Functions
```cpp
void BoxcarFilter(uint16_t passes, std::vector<DataPoints> &points, const uint16_t window_size)
```

**Purpose:** Applies  moving average filter to reduce noise in spectral data.

**Algorithm:** 
1. **Double Buffering:** Uses two arrays to avoid overwriting data during computation
2. **Cyclic Averaging:** For each point, averages (window_size) neighbors
3. **Edge Handling:** Uses cyclic/wrap-around indexing at data boundaries 
4. **Multiple Passes:** Repeats filtering process for stronger smoothing
5. **Hand-Rolled Loops:** Processes 4 iterations per loop for efficiency.

**Parameters:**
- `passes`: Number of times to apply filter (more passes = more smoothing)
- `points`: Data to filter (modified in-place)
- `window_size`: Number of points in averaging window (must be odd)

**Performance Optimizations:**
- Reciprocal multiplication instead of division
- Incremental sum updates (add one, subtract one)
- Pointer swapping between passes
- Loop unrolling by factor of 4

---

```cpp
template <int WINDOW_SIZE> 
void SavGol_Filter(std::vector<DataPoints> & points, const SavGolCoeffs &coeffs, uint16_t passes)
```

**Purpose:** Applies Savitzky-Golay filter for noise reduction while preserving peak shape.

**Algorithm:**
1. **Weighted Convolution:** Applies pre-computed polynomial fitting coefficients
2. **Template Specialization:** Compile-time optimization for window_size = 5
3. **Double Buffering:** Same efficient buffer strategy as boxcar filter
4. **Multiple Passes:** Iterative application for desired smoothness

**Why SG is Better Than Boxcar:**
- Fits a polynomial to local data (preserves peak shape)
- Better frequency response (less distortion)
- Maintains peak heights and positions better

**Parameters:**
- `WINDOW_SIZE`: Template parameter (5, 11, or 17)
- `points`: Data to filter
- `coeffs`: Pre-computed convolution coefficients
- `passes`: Number of filter applications

**Template Optimization:** The `if constexpr` allows compiler to generate specialized code for 5-point filters.

---

### Cubic Spline Functions
```cpp
std::vector<double> M_values(const std::vector<DataPoints> &points)
```

**Purpose:** Computes second derivatives (M values) at each data point for natural cubic spline.

**Math Background**: Natural cubic splines require the second derivative M at each point. These are found by solving:
$$2(h_{i-1} + h_{i})M_{i} +h_{i}M_{i+1}+h_{i-1}M_{i-1}=6\left[  \frac{y_{i+1}-y_{i}}{h_{i}} -\frac{y_{i}-y_{i-1}}{h_{_{i-1}}}  \right]$$
With boundary conditions: $M_{0} =M_{n}=0$ (natural spline)

**Algorithm:**
1. Calculate intervals $h_{i}=x_{i+1}-x_{i}$
2. Set up tridiagonal system of equations
3.  Solve using Thomas Algorithm'
4. Add boundary conditions ($M[0]=M[n]=0$)

**Parameters:**
- `points`: Data points to fit spline through

**Returns:** Vector of M values (second derivatives) at each point

---

```cpp
std::vector<double> Thomas_Algorithm(diagonal, upper, lower, rhs)
```

**Purpose:** Solves tridiagonal linear systems efficiently (used for spline fitting).

**Mathematical Background:** A tridiagonal system looks like:

```
[b₁  c₁  0   0  ...] [x₁]   [d₁]
[a₁  b₂  c₂  0  ...] [x₂]   [d₂]
[0   a₂  b₃  c₃ ...] [x₃] = [d₃]
...                   ...    ...
```

**Algorithm (Two-Pass):**

**Forward Elimination:**

```
c'₁ = c₁/b₁
d'₁ = d₁/b₁
For i = 2 to n:
    c'ᵢ = cᵢ/(bᵢ - aᵢ₋₁×c'ᵢ₋₁)
    d'ᵢ = (dᵢ - aᵢ₋₁×d'ᵢ₋₁)/(bᵢ - aᵢ₋₁×c'ᵢ₋₁)
```

**Back Substitution:**

```
xₙ = d'ₙ
For i = n-1 to 1:
    xᵢ = d'ᵢ - c'ᵢ×xᵢ₊₁
```

**Complexity:** O(n) vs O(n³) for general systems

**Parameters:**

- `diagonal`: Main diagonal elements (bᵢ)
- `upper`: Super-diagonal elements (cᵢ)
- `lower`: Sub-diagonal elements (aᵢ)
- `rhs`: Right-hand side values (dᵢ)

**Returns:** Solution vector x

---

```cpp
std::vector<SplineCoefficients> Calculate_Coefficients(points, M)
```

**Purpose:** Converts M values into cubic polynomial coefficients for each interval.

**Mathematical Formulas:** For interval i (between points i and i+1):


$$\begin{gather}
a_i = y_{i} \\
b_i = (y_{i+1} - y_i)/h_i - h_i/6 × (M_{i+1} + 2M_i)\\
c_i = M_i / 2\\
d_i = (M_{i+1} - M_i) / (6h_i)\\
\end{gather}
$$



Where $h_i = x_{i+1} - x_i$

**Resulting Cubic Polynomial:**
$$S_i(x) = a + b(x-x_i) + c(x-x_i)² + d(x-x_i)³$$
**Parameters:**

- `points`: Original data points
- `M`: Second derivative values from M_values()

**Returns:** Vector of SplineCoefficients (one per interval)

---

```cpp
double evaluate_spline(double x, points, coeffs)
```

**Purpose:** Evaluates the cubic spline function at any x-coordinate.

**Algorithm:**

1. **Find Interval:** Determine which interval x falls in
2. **Handle Edges:** Extrapolate if x is outside data range
3. **Evaluate Polynomial:** Use Horner's method for efficiency
4. **Handle Ordering:** Works with both ascending and descending x-values

**Evaluation Formula:**

$$\begin{gather}
S(x) = a + b×dx + c×dx^{2} + d×dx^{3} \\
\text{where } dx = x - x_{\text{start}}
\end{gather}$$

**Parameters:**
- `x`: Position to evaluate
- `points`: Original data
- `coeffs`: Spline coefficients

**Returns:** Interpolated y-value at position x

**Edge Cases:**

- If x < min(data): uses first interval's polynomial
- If x > max(data): uses last interval's polynomial

---
## Peak Detection
```cpp
double Baseline_Crossing(double x1, double x2, double baseline, points, coeffs, double tolerance)
```

**Purpose:** Finds the exact x-coordinate where the spline crosses the baseline.

**Algorithm: Bisection Method**

1. Start with interval $[x_{1}, x_{2}]$where function changes sign
2. Evaluate midpoint: mid = (left + right)/2
3. Check which half contains the crossing
4. Repeat until interval < tolerance

**Mathematical Condition:**
$$f(x) = spline(x) - baseline = 0$$
**Convergence:**
- Guaranteed convergence for continuous functions
- Error halves each iteration
- Stops when interval < tolerance 

**Parameters:**
- `x1, x2`: Bracketing interval
- `baseline`: Threshold value
- `points, coeffs`: Spline data
- `tolerance`: Desired precision

**Returns:** x-coordinate of baseline crossing

---

```cpp
 std::vector<Peak> Finding_Peak(points, coeffs, baseline, tolerance)
```

**Purpose:** Identifies all peaks in the spectrum that exceed the baseline.

**Algorithm (State Machine):**
```mermaid
graph TD
    Start([Start Peak Detection]) --> Init[in_peak = false]
    Init --> Loop{For each point i}
    
    Loop -->|Next| Eval[Evaluate spline at x_i and x_i+1]
    
    Eval --> Check1{curr > baseline?}
    Check1 -->|No| Check2{in_peak?}
    Check1 -->|Yes| Check3{in_peak?}
    
    Check3 -->|No| StartPeak[Start new peak<br/>Find crossing point A]
    StartPeak --> Track[Track maximum]
    Track --> Loop
    
    Check3 -->|Yes| Update{curr_y > max?}
    Update -->|Yes| UpdateMax[Update max_x and max_value]
    Update -->|No| Loop
    UpdateMax --> Loop
    
    Check2 -->|No| Loop
    Check2 -->|Yes| CheckNext{next > baseline?}
    
    CheckNext -->|Yes| Loop
    CheckNext -->|No| EndPeak[End peak<br/>Find crossing point B]
    EndPeak --> Save[Save peak to vector]
    Save --> Reset[in_peak = false]
    Reset --> Loop
    
    Loop -->|Done| Return([Return peak vector])
    
    style Start fill:#90EE90
    style Return fill:#FFB6C1
    style StartPeak fill:#FFD700
    style EndPeak fill:#FF6347
```


**Detailed Steps:**
1. **Scan Through Data:** Evaluate spline at each data point
2. **Detect Peak Start:** Signal goes above baseline
    - Use bisection to find exact crossing point
    - Initialize peak tracking
3. **Track Maximum:** While in peak, track highest point
4. **Detect Peak End:** Signal goes below baseline
    - Use bisection to find exact crossing point
    - Save peak information
5. **Repeat:** Continue scanning for next peak

**Parameters:**
- `points`: Spectral data
- `coeffs`: Spline coefficients
- `baseline`: Detection threshold
- `tolerance`: Precision for crossing detection

**Returns:** Vector of Peak objects

**Bug Handling:** Includes safety check for unclosed peaks at end of data.

---

## Integration Methods
```cpp
template <typename Func> 
double Simpson_Composite(Func &f, double a, double b, int n)
```

**Purpose:** Implements composite Simpson's 1/3 rule for numerical integration.

**Mathematical Formula:**

$$
\begin{gather}
\int_{a}^{b} f(x)dx ≈ \left( \frac{h}{3} \right)[f(x_{0}) + 4f(x_{1}) + 2f(x_{2}) + 4f(x_{3}) + ... + f(x_{n})] \\
\text{where } h = \frac{b-a}{n}
\end{gather}
$$


**Coefficients Pattern:**
$$1, 4, 2, 4, 2, 4, ..., 2, 4, 1$$

**Algorithm:**

1. Ensure n is even (Simpson's requires even number of intervals)
2. Calculate step size h
3. Sum function values with alternating weights (4, 2)
4. Include endpoints with weight 1
5. Multiply by h/3

**Parameters:**
- `f`: Function to integrate (lambda or function pointer)
- `a, b`: Integration limits
- `n`: Number of sub-intervals (automatically adjusted to even)

**Returns:** Approximate integral value

**Error:** O(h⁴) - very accurate for smooth functions

---
```cpp
void Newton_Cotes(peaks, points, coeffs, baseline)
```

**Purpose:** Calculates peak areas using Newton-Cotes (Simpson) integration.

**Algorithm:**

1. For each peak:
    - Extract integration limits $[start_{x}, end_{x}]$
    - Create adjusted function: $f(x) = spline(x) - baseline$
    - Apply Simpson_Composite with n=500 intervals
    - Store result in `peak.area`

**Parameters:**
- `peaks`: Vector of detected peaks (modified with area values)
- `points, coeffs`: Spline representation
- `baseline`: Value to subtract (integrate above baseline)

**Why Subtract Baseline:** Only the signal above baseline counts toward peak area.

**Fixed n=500:** Provides good accuracy-to-speed ratio for typical NMR peaks.

---

```cpp
void Romberg(peaks, points, coeffs, baseline, tolerance, max_order=7)
```

**Purpose:** Computes peak areas using Romberg integration with Richardson extrapolation.

**Mathematical Background:** Romberg integration combines trapezoidal rule with Richardson extrapolation:


$$\begin{gather}
R[i,0] = \text{Trapezoidal estimate with } 2^{i} \text{ intervals} \\
R[i,j] = R[i,j-1] + \frac{R[i,j-1] - R[i-1,j-1]}{(4^{i} - 1)}
\end{gather}
$$

**Romberg Table:**

```
R[0,0]
R[1,0]  R[1,1]
R[2,0]  R[2,1]  R[2,2]
R[3,0]  R[3,1]  R[3,2]  R[3,3]
...
```

Each column is one order higher accuracy.

**Algorithm:**
1. **Order 0:** Simple trapezoidal rule
2. **Order 1:** Add midpoints, extrapolate (Simpson's rule )
3. **Order 2+:** Continue refinement
4. **Convergence Check:** Stop when successive estimates differ < tolerance
5. **Max Order:** Limit iterations (typically 7)

**Parameters:**
- `peaks`: Peaks to integrate
- `points, coeffs, baseline`: Spline data
- `tolerance`: Convergence criterion
- `max_order`: Maximum refinement level

**Advantages:**
- Adaptive accuracy
- Very efficient for smooth functions
- Automatic convergence detection

---

```cpp
void Adaptive(peaks, points, coeffs, baseline, tolerance)
```

**Purpose:** Uses adaptive Simpson's rule to integrate peaks with automatic error control.

**Algorithm (Recursive):**
1. **Initial Estimate:** Compute Simpson's rule on $[a,b]$
2. **Split Interval:** Divide into $[a,c] $and $[c,b]$
3. **Refined Estimate:** Compute Simpson's on each half
4. **Error Estimate:** Compare initial vs refined

$$   error ≈ \frac{|refined - initial|}{15} $$

5. **Decision:**
    - If error < tolerance: Accept refined value
    - Else: Recursively subdivide each half

**Parameters:**
- `peaks`: Peaks to integrate
- `points, coeffs, baseline`: Spline data
- `tolerance`: Target accuracy

**Advantages:**
- Automatically focuses computation on difficult regions
- Guaranteed accuracy within tolerance
- Efficient for functions with varying complexity

**Max Depth:** Limited to 50 levels to prevent infinite recursion

---

```cpp
void Quadrature(peaks, points, coeffs, baseline)
```

**Purpose:** Performs Gauss-Legendre quadrature using 64 pre-computed nodes and weights.

**Mathematical Background:** Gauss-Legendre quadrature is optimal for polynomial integrands:


$$\int_{-1}^1 f(x)dx ≈ \sum i=1^{n} w_{i} \cdot f(x_{i})$$


For arbitrary interval $[a,b]$, transform:


$$\begin{gather}
x = \frac{b-a}{2} \cdot t + \frac{b+a}{2} \\
\int_{a}^b f(x)dx = \frac{b-a}{2} \cdot \int_{-1}^{1} f(\frac{b-a}{2}\cdot t + \frac{b+a}{2}) dt
\end{gather}
$$


**Algorithm:**
1. For each peak:
    - Get limits$ [a, b]$
    - Transform from $[a,b] \text{ to } [-1,1]$
    - Evaluate function at 64 Gauss nodes
    - Multiply by corresponding weights
    - Sum and scale by $\frac{b-a}{2}$

**Parameters:**
- `peaks`: Peaks to integrate
- `points, coeffs, baseline`: Spline data

**Advantages:**
- Exact for polynomials up to degree $2n-1$ (127 for n=64!)
- Extremely accurate for smooth functions
- Fixed computational cost (always 64 evaluations)

**Why 64 Points?** Excellent balance of accuracy and speed for NMR applications.

---

## Numerical Integration Comparison

| Method         | Accuracy     | Speed    | Best For                           |
| -------------- | ------------ | -------- | ---------------------------------- |
| Newton-Cotes   | O(h⁴)        | Fast     | Smooth functions, fixed accuracy   |
| Romberg        | O(h^2k)      | Medium   | When you want adaptive accuracy    |
| Adaptive       | User-defined | Variable | Functions with localized features  |
| Gauss-Legendre | Very High    | Fast     | Smooth functions, maximum accuracy |

**Key Concepts:**
- **Order of Accuracy:** How fast error decreases as step size h decreases
- **Adaptive Methods:** Automatically adjust computation to maintain accuracy
- **Quadrature:** Family of methods using weighted sums at specific points