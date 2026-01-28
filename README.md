# PDE Project – Heat and Wave Equations

![Python](https://img.shields.io/badge/Python-3.12+-blue)
![LaTeX](https://img.shields.io/badge/LaTeX-XeLaTeX-brightgreen)
![Status](https://img.shields.io/badge/Status-Completed-success)
![University](https://img.shields.io/badge/University-Kharazmi%20University-informational)

---

## 📘 Abstract

This project presents analytical, symbolic, and numerical solutions of classical **Partial Differential Equations (PDEs)**, namely the **heat equation** and the **wave equation**. Solutions are obtained using **separation of variables**, **Fourier series**, and **D’Alembert’s formula**, and are implemented in Python with a strong emphasis on mathematical correctness and visualization.  
A complete **Persian LaTeX report** accompanies the code and documents all derivations and results.

---

## 📁 Project Structure

```
pde_project/
├── run_all.py
├── README.md
├── requirements.txt
├── src/
│   ├── __init__.py
│   ├── common.py
│   ├── heat_dirichlet.py
│   ├── heat_neumann.py
│   ├── wave_fixed.py
│   ├── dalembert.py
│   └── plotting.py
├── figures/
│   ├── heat_dirichlet/
│   ├── heat_neumann/
│   ├── wave_fixed/
│   └── dalembert/
└── report/
└── report_fa.tex

````

---

## 🧮 Mathematical Content

### Part A – Heat Equation
- 1D heat equation on a finite rod
- Homogeneous **Dirichlet boundary conditions**
- Homogeneous **Neumann boundary conditions**
- Fourier sine and cosine series
- Initial conditions:
  - Single sine mode
  - Polynomial function
  - Piecewise (step) function
- Convergence of partial sums
- Maximum temperature and total heat decay

### Part B – Wave Equation
- Vibrating string with fixed ends
- Separation of variables
- Physical cases:
  - Plucked string
  - Struck string
  - General motion
- Energy conservation verification
- Infinite string and **D’Alembert’s solution**
- Symbolic verification of the wave equation
- Traveling wave animation

---

## 🛠 Requirements

Install dependencies with:

```bash
pip install -r requirements.txt
````

Required packages:

* `sympy`
* `numpy`
* `scipy`
* `matplotlib`

---

## ▶️ Running the Code

From the project root directory:

```bash
python run_all.py
```

All figures and animations are automatically saved in the `figures/` directory.

---

## 📄 Report (LaTeX)

The full report is written in **Persian** and located at:

```
report/report_fa.tex
```

To compile the report:

```bash
xelatex report_fa.tex
xelatex report_fa.tex
```

> **Note:** XeLaTeX and the `xepersian` package are required.

---

## 🧑‍🏫 Academic Information

* **Course:** Partial Differential Equations
* **Instructor:** Dr. Maryam Mohammadi
* **University:** Kharazmi University
* **Report Language:** Persian
* **Tools:** Python, SymPy, NumPy, SciPy, Matplotlib, XeLaTeX

---

## 👥 Authors

* **Mahdi Mohammadi Khah**
* **Mohammad Reza Afshar**

---

## 🧹 Code Quality & Style

* Clear and consistent variable naming
* Modular design (`src/` structure)
* Functions include **docstrings** explaining:

  * Mathematical meaning
  * Parameters
  * Returned values
* Symbolic computation is preferred; numerical methods are used when necessary
* Plotting and computation are separated for clarity

---

## 📌 Notes

* Symbolic computations are used whenever possible.
* Numerical integration is applied when symbolic integration becomes difficult.
* The project balances **theoretical rigor** and **computational clarity**.

