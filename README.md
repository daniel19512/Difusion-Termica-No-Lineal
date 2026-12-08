# Difusión térmica no lineal mediante diferencias finitas

- **Integrantes.** Daniel Alejandro Berrio Restrepo y Luis Eduardo Miño Castillo.
- **Asignatura.** Análisis Numérico.
- **Programa.** Ciencias de la Computación.
- **Universidad.** Universidad Nacional de Colombia, sede Manizales.
- **Profesor.** Carlos Daniel Acosta Medina.

[Informe (PDF)](informe/informe.pdf) · [Póster (PDF)](poster/poster.pdf)

## Problema y objetivos

Estudiamos la evolución de la temperatura adimensional de una barra unidimensional cuya difusividad depende de la temperatura. El objetivo es implementar FTCS y BTCS, verificar su consistencia con soluciones conocidas y comparar la convergencia, la estabilidad y el trabajo computacional en los ensayos del proyecto.

$$
\partial_t u=\partial_{xx} A(u),\qquad A(u)=\tfrac12 u|u|,\qquad 0<x<1.
$$

Para temperaturas no negativas, la ecuación se escribe como $u_t=(u\,u_x)_x$. La difusión puede degenerar donde $u=0$. Se prescribe $u(x,0)=u_0(x)$ y se imponen condiciones de Dirichlet $u(0,t)=g_0(t)$ y $u(1,t)=g_1(t)$.

| Caso | Perfil inicial $u_0(x)$ | Extremos $(g_0(t),g_1(t))$ |
| --- | --- | --- |
| Afín | $1+x/2$ | $(1+t/4,\ 1.5+t/4)$ |
| A | $(1+x)^2/4$ | $(1,\ 4)/(4-6t)$ |
| B | $1+0.5\sin^8(\pi x)$ | $(1,\ 1)$ |
| Estabilidad | $1+10^{-6}\sin((N-1)\pi x)$ | $(1,\ 1)$ |
| Pulso | $\max(1-16(x-0.5)^2,0)^2$ | $(0,\ 0)$ |

## Métodos

Con paso espacial $h=1/N$ y paso temporal $k=T/M$, ambos esquemas usan diferencias centradas para aproximar la segunda derivada espacial de $A(u)$. **FTCS** evalúa estas diferencias con el perfil del paso anterior. **BTCS** las evalúa con el perfil del paso nuevo y resuelve el sistema no lineal mediante Newton-Raphson amortiguado, con jacobiano tridiagonal y tolerancia de residuo de $10^{-12}$.

Para soluciones suaves, ambos esquemas son de primer orden en el tiempo y segundo orden en el espacio. Al refinar con $k=0.2h^2$, las dos contribuciones al error son de orden $h^2$, como se observa en el caso A.

## Experimentos y resultados

| Ensayo | Qué se estudia | Resultado de MATLAB |
| --- | --- | --- |
| E1 · Solución afín | Error máximo en toda la malla espacio-temporal | $6.22\times10^{-15}$ en FTCS y $1.11\times10^{-14}$ en BTCS |
| E2 · Caso A | Error frente a la solución exacta $(1+x)^2/(4-6t)$ | Orden cercano a dos con $k=0.2h^2$ |
| E3 · Caso B | Diferencias entre mallas sucesivas y evolución del perfil | Orden cercano a dos en las diferencias entre mallas con $k=0.2h^2$ y temperatura entre 1 y 1.5 |
| E4 · Refinamiento temporal | BTCS en el caso A con $N=80$ y duplicación de $M$ | Orden temporal observado cercano a uno |
| E5 · Estabilidad | Amplificación de un modo de alta frecuencia | FTCS amplifica con $r=0.6$ y amortigua con $r=0.25$. BTCS amortigua con $r=0.6$ |
| E6 · Pulso térmico | Difusión degenerada hasta $T=0.01$ | El perfil se ensancha y conserva su integral, con variaciones del orden del redondeo |
| E7 · Error y coste | Actualizaciones nodales y correcciones de Newton en el caso A | Cada paso de FTCS actualiza los nodos interiores. BTCS resuelve además un sistema tridiagonal por corrección |

### Figuras de MATLAB

**Caso A.** La pendiente del error final en norma $L^1$ discreta concuerda con el orden dos observado con $k=0.2h^2$.

![Convergencia del error para FTCS y BTCS en el caso A](matlab/resultados_matlab/a_error.png)

**Caso B.** Los perfiles BTCS en cuatro instantes muestran cómo disminuye el exceso de temperatura en el interior.

![Perfiles de temperatura en el caso B](matlab/resultados_matlab/b_perfiles.png)

**Estabilidad.** La gráfica muestra la evolución, durante 15 pasos, de la amplitud del modo perturbado.

![Amplitud relativa del modo de alta frecuencia durante quince pasos](matlab/resultados_matlab/estabilidad.png)

**Pulso térmico.** El perfil final se ensancha y disminuye su máximo. El ensayo usa FTCS con $N=200$ y $M=2000$.

![Perfiles inicial y final del pulso térmico](matlab/resultados_matlab/degenerada.png)

## Ejecutar en MATLAB

Desde la raíz del repositorio, en MATLAB de escritorio o MATLAB Online:

~~~matlab
run('matlab/experimentos.m')
~~~

Desde la carpeta **matlab/** ejecute `experimentos`.

Por defecto, el script escribe los cinco CSV, las cuatro figuras en PDF vectorial y PNG a 300 dpi, y el archivo **diagnosticos.txt** en **matlab/resultados_matlab/**. El registro incluye la versión de MATLAB y los diagnósticos de E1, E3 y E6. El script verifica que cada archivo exista y tenga contenido, y genera **matlab/resultados_matlab.zip**.

Para conservar las exportaciones incluidas, ejecute desde la raíz del repositorio en MATLAB Online:

~~~matlab
setenv('DIFUSION_RESULTADOS', fullfile(pwd, 'matlab', 'resultados_matlab_revision'));
run('matlab/experimentos.m')
setenv('DIFUSION_RESULTADOS', '');
~~~

En el panel **Files** de MATLAB Online, abra la carpeta **matlab**, haga clic derecho en **resultados_matlab_revision.zip** y seleccione **Download**.

Los resultados publicados proceden de MATLAB Online R2026b Update 2, en Linux x86-64 (GLNXA64), y se calcularon en doble precisión. [Diagnósticos de MATLAB](matlab/resultados_matlab/diagnosticos.txt)

## Ejecutar en Google Colab

[![Abrir en Google Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/daniel19512/Difusion-Termica-No-Lineal/blob/main/colab/Difusion_Termica.ipynb)

1. Abra el cuaderno en Colab y seleccione el valor de **MODO** en la primera celda de código.
2. Elija **Entorno de ejecución → Ejecutar todas**.
3. Use **rapido** para la demostración con mallas moderadas o **completo** para reproducir los parámetros de MATLAB y comparar las tablas con los CSV originales. El modo completo requiere más tiempo por las mallas finas de E2 y E3.

El cuaderno es una implementación complementaria con NumPy, SciPy, Matplotlib y Pandas. Los resultados académicos del informe y del póster se obtuvieron en MATLAB. Las figuras del cuaderno identifican el modo de ejecución utilizado. [Cuaderno en el repositorio](colab/Difusion_Termica.ipynb)

## Ejecutar el cuaderno localmente

Desde la raíz del repositorio, cree el entorno virtual:

~~~sh
python -m venv .venv
~~~

Active el entorno. En Windows (PowerShell):

~~~powershell
.\.venv\Scripts\Activate.ps1
~~~

En Linux o macOS:

~~~sh
source .venv/bin/activate
~~~

Instale las dependencias, registre el kernel dentro del entorno y ejecute el cuaderno:

~~~sh
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m ipykernel install --sys-prefix --name difusion-termica --display-name "Python (.venv · Difusión térmica)"
python -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=difusion-termica --ExecutePreprocessor.timeout=600 colab/Difusion_Termica.ipynb
~~~

El cuaderno se publica con **MODO = "completo"** y las salidas guardadas. GitHub muestra las tablas, los resultados y las cuatro figuras directamente en la vista del archivo.

## Estructura

| Ruta | Contenido |
| --- | --- |
| [matlab/](matlab/) | Script de los siete ensayos y solucionador |
| [matlab/resultados_matlab/](matlab/resultados_matlab/) | Cinco CSV, cuatro figuras en PDF y PNG y registro de diagnósticos de MATLAB |
| [colab/](colab/) | Cuaderno de Python |
| [informe/](informe/) | Informe compilado y subcarpeta con las fuentes, tablas y figuras |
| [poster/](poster/) | Póster compilado y subcarpeta con las fuentes, logo y figuras |

Para recompilar los documentos, use la subcarpeta de recursos del documento correspondiente. [Instrucciones del informe](informe/recursos/LEEME.md) · [Instrucciones del póster](poster/recursos/LEEME.md)

## Referencias principales

- Hahn, D. W. y Özişik, M. N. (2012). *Heat Conduction*, 3.ª ed. Wiley. [DOI](https://doi.org/10.1002/9781118411285)
- Özişik, M. N., Orlande, H. R. B., Colaço, M. J. y Cotta, R. M. (2017). *Finite Difference Methods in Heat Transfer*, 2.ª ed. CRC Press.
- LeVeque, R. J. (2007). *Finite Difference Methods for Ordinary and Partial Differential Equations*. SIAM. [DOI](https://doi.org/10.1137/1.9780898717839)
- Vázquez, J. L. (2007). *The Porous Medium Equation: Mathematical Theory*. Oxford University Press. [DOI](https://doi.org/10.1093/acprof:oso/9780198569039.001.0001)
