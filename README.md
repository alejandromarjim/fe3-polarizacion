# Polarización: Malus, Fresnel y vector de Stokes

*[English below](#english)*

Análisis de las tres partes cuantitativas de la práctica (ángulo de Brewster con ajuste de Fresnel, ley de Malus con polarizadores reales y vector de Stokes con las seis medidas del guion) y un código de partida para la tarea computacional (el polarímetro con matrices de Mueller: elipse de cada estado, efecto de una lámina mal girada o con otro retardo, e incertidumbre de $P$ por Monte Carlo). Se puede trabajar en **MATLAB** o en **Python**.

**Carpetas:** elija la de MATLAB o la de Python; las dos hacen lo mismo.
- `matlab/`: los programas de MATLAB (en `matlab/en/`, con los comentarios en inglés).
- `python/`: los mismos programas en Python, como archivos `.py` y como cuadernos de Jupyter `.ipynb` (en `python/en/`, con los comentarios en inglés), y `requirements.txt` con las librerías.
- `datos/`: datos de ejemplo **simulados** para probar el código antes de la práctica.

**Datos de ejemplo** (`datos/`):

- `brewster_ejemplo.csv`: ángulo de incidencia (grados), $I_p$ e $I_s$ (µW), reflejadas por un vidrio de $n = 1{,}62$.
- `malus_ejemplo.csv`: ángulo del analizador (grados) e $I$ (µW), con el cero del analizador desplazado 8° y un 1,5 % de fuga.
- Las seis intensidades de los dos casos de Stokes (lineal a +30° y una elíptica) están escritas en el propio programa.

Los datos de ejemplo son de **otro sistema** distinto del de la práctica (un vidrio de índice 1,62 y otros estados de polarización), así que sirven para aprender a usar el código, no para el informe.

**Con sus datos:** guárdelos como CSV con una fila de cabecera y el mismo orden de columnas que los de ejemplo, con los nombres de la tabla, en la misma carpeta que el programa que vaya a usar (`matlab/` o `python/`). Si el programa no los encuentra, usa los de ejemplo y lo dice al empezar.

**Descargar:** botón verde «Code» → «Download ZIP» y descomprima la carpeta.

## Opción 1: MATLAB (carpeta `matlab/`)

| Archivo | Para qué |
|---|---|
| `matlab/analisis_polarizacion.m` | Parte I: $\theta_B$ y $n'$ con el mínimo de $I_p$ y con un ajuste de Fresnel a las dos curvas. Parte II: ajuste de Malus $I = A\cos^2(\theta-\theta_0) + I_\text{min}$. Parte III: vector de Stokes normalizado (seis medidas), grado de polarización, forma de la elipse y comprobación de que las tres parejas suman lo mismo. Sus datos: `brewster.csv` y `malus.csv`; las intensidades de Stokes se escriben en el programa. |
| `matlab/starter_code_mueller.m` | **Código de partida** de la tarea computacional: ya tiene la matriz de Mueller de un polarizador real, las cuatro medidas lineales de la Parte III, el caso A ideal y la trayectoria del campo. Faltan la matriz de la lámina, las medidas circulares, el paso de Stokes a la elipse, el barrido de imperfecciones y el Monte Carlo (marcados con `TODO`). Ejecútelo escribiendo `starter_code_mueller`. |

**Necesita:** MATLAB R2019a o posterior (usa `readmatrix`), sin toolboxes. Ejecute los programas desde la carpeta `matlab/` (o `matlab/en/`).

## Opción 2: Python (carpeta `python/`, sin MATLAB)

| Archivo | Para qué |
|---|---|
| `python/analisis_polarizacion.py` y `.ipynb` | El mismo análisis, con `scipy.optimize.curve_fit`. |
| `python/starter_code_mueller.py` y `.ipynb` | El mismo código de partida (el cuaderno explica cada paso; funciona también en Google Colab). |
| `python/en/` | Las mismas versiones con los comentarios en inglés. |

**Librerías** (`python/requirements.txt`): numpy, scipy, matplotlib y jupyter.

**Instalación (una vez):**
1. Instale Python 3.9 o posterior. Lo más sencillo es [Anaconda](https://www.anaconda.com/download), que ya trae casi todo; también vale Python de [python.org](https://www.python.org/downloads/).
2. Abra una terminal (en Windows, *Anaconda Prompt*), entre en la carpeta `python/` del repositorio e instale las librerías:
   ```
   pip install -r requirements.txt
   ```

**Uso:** los archivos `.py` se ejecutan con `python archivo.py` desde la carpeta `python/`. Los cuadernos `.ipynb` se abren con Jupyter (`jupyter notebook` o `jupyter lab` en la carpeta `python/`), con VS Code o subiéndolos a Google Colab; se ejecutan celda a celda (Mayús + Intro).

---

Física Experimental III · Grado en Física · Universidad de Castilla-La Mancha (Toledo). El guion completo de la práctica está en el Campus Virtual.

<a id="english"></a>
# English: Polarisation: Malus, Fresnel and Stokes vector

Analysis of the three quantitative parts of the experiment (Brewster angle with a Fresnel fit, Malus law with real polarisers and Stokes vector with the six measurements of the lab script) and starter code for the computational task (the polarimeter with Mueller matrices: ellipse of each state, effect of a rotated plate or of another retardance, and uncertainty of $P$ by Monte Carlo). You can work in **MATLAB** or in **Python**.

**Folders:** choose the MATLAB one or the Python one; both do the same.
- `matlab/`: the MATLAB programs (in `matlab/en/`, with comments in English).
- `python/`: the same programs in Python, as `.py` files and as Jupyter notebooks `.ipynb` (in `python/en/`, with comments in English), and `requirements.txt` with the libraries.
- `datos/`: **simulated** sample data to try the code before the lab session.

**Sample data** (`datos/`):

- `brewster_ejemplo.csv`: angle of incidence (degrees), $I_p$ and $I_s$ (µW), reflected by a glass with $n = 1.62$.
- `malus_ejemplo.csv`: analyser angle (degrees) and $I$ (µW), with the analyser zero shifted by 8° and 1.5 % leakage.
- The six intensities of the two Stokes cases (linear at +30° and an elliptical one) are written in the program itself.

The sample data come from **a different system** from the one in the lab session (a glass of index 1.62 and other polarisation states), so they are for learning to use the code, not for the report.

**With your data:** save them as CSV files with one header row and the same column order as the sample ones, with the names in the table, in the same folder as the program you are going to use (`matlab/` or `python/`). If the program does not find them, it uses the sample data and says so at the start.

**Download:** green “Code” button → “Download ZIP” and unzip the folder.

## Option 1: MATLAB (`matlab/` folder)

| File | Purpose |
|---|---|
| `matlab/en/polarisation_analysis.m` | Part I: $\theta_B$ and $n'$ from the minimum of $I_p$ and with a Fresnel fit to both curves. Part II: Malus fit $I = A\cos^2(\theta-\theta_0) + I_\text{min}$. Part III: normalised Stokes vector (six measurements), degree of polarisation, shape of the ellipse and check that the three pairs add up to the same value. Your data: `brewster.csv` and `malus.csv`; the Stokes intensities are written in the program. |
| `matlab/en/starter_code_mueller.m` | **Starter code** for the computational task: it already has the Mueller matrix of a real polariser, the four linear measurements of Part III, the ideal case A and the path of the field. The matrix of the plate, the circular measurements, the step from Stokes to the ellipse, the sweep of imperfections and the Monte Carlo are missing (marked with `TODO`). Run it by typing `starter_code_mueller`. |

**Requires:** MATLAB R2019a or later (it uses `readmatrix`), no toolboxes. Run the programs from the `matlab/` folder (or `matlab/en/`).

## Option 2: Python (`python/` folder, without MATLAB)

| File | Purpose |
|---|---|
| `python/en/polarisation_analysis.py` and `.ipynb` | The same analysis, with `scipy.optimize.curve_fit`. |
| `python/en/starter_code_mueller.py` and `.ipynb` | The same starter code (the notebook explains each step; it also works on Google Colab). |
| `python/` | Spanish versions. |

**Libraries** (`python/requirements.txt`): numpy, scipy, matplotlib and jupyter.

**Installation (once):**
1. Install Python 3.9 or later. The easiest option is [Anaconda](https://www.anaconda.com/download), which already includes almost everything; Python from [python.org](https://www.python.org/downloads/) also works.
2. Open a terminal (on Windows, *Anaconda Prompt*), go into the `python/` folder of the repository and install the libraries:
   ```
   pip install -r requirements.txt
   ```

**Usage:** the `.py` files run with `python file.py` from the `python/` folder. The `.ipynb` notebooks open with Jupyter (`jupyter notebook` or `jupyter lab` in the `python/` folder), with VS Code or by uploading them to Google Colab; run them cell by cell (Shift + Enter).

---

Experimental Physics III · BSc in Physics · University of Castilla-La Mancha (Toledo). The full lab script is on the Virtual Campus.
