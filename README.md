# Numerical Analysis Solver

**Numerical Analysis Solver** is a command-line tool developed in C that implements various numerical methods for solving mathematical problems. The program features a custom equation parser, allowing users to input functions directly as strings (e.g., `3x^2 + sin(x)`).

## 🚀 Features

The tool includes implementations for the following 10 numerical methods:

### Root Finding
* **Bisection Method**
* **Regula-Falsi Method**
* **Newton-Raphson Method**

### Linear Algebra
* **Matrix Inversion** (NxN)
* **Gauss Elimination**
* **Gauss-Seidel Method**

### Calculus
* **Numerical Differentiation** (Forward, Backward, Central)
* **Simpson's Rules** (1/3 and 3/8)
* **Trapezoidal Rule** (Numerical Integration)

### Interpolation
* **Gregory-Newton Interpolation** (Forward Difference)

---

## 🛠️ Installation & Usage

### Prerequisites
* GCC Compiler (or any standard C compiler)
* Standard C Libraries (`math.h`, `stdlib.h`, `stdio.h`)

### Compilation
To compile the project, run the following command in your terminal:

```bash
gcc src/main.c -o solver -lm
```
*(Note: The `-lm` flag is required to link the math library.)*

### Running the Program
```bash
./solver
```

---

## 📝 Input Syntax

The program accepts mathematical equations as strings. Supported formats are listed below:

| Operation | Format | Example |
| :--- | :--- | :--- |
| **Polynomials** | `ax^b` | `3x^2`, `-5x^3` |
| **Exponentials** | `a*b^(c)` | `2*e^(x)` |
| **Logarithms** | `alog_b(d)` | `5log_10(x)` |
| **Trigonometry** | `afunc^b(c)` | `sin(x)`, `2cos^2(x)` |

> **Important:** Please ensure explicit syntax is used. Avoid nested arithmetic inside parentheses (e.g., use `0.5x` instead of `(1/2)x`).

---

## 📂 Project Structure

```text
.
├── src/
│   └── main.c          # Main source code
├── docs/
│   └── Report.pdf      # Technical documentation
└── README.md           # This file
```

## 👤 Author

**Gürsel Uyanık**
* Computer Engineering Student
* Yildiz Technical University