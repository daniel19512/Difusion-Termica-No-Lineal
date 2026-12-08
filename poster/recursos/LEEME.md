# Compilación del póster

Desde esta carpeta, ejecute `pdflatex -output-directory=.. poster.tex` tres veces para resolver las referencias y guardar el PDF en la carpeta superior. En Overleaf, importe el contenido de esta carpeta en la raíz del proyecto y seleccione `poster.tex` como documento principal y pdfLaTeX como compilador.

El código QR se genera con el paquete `qrcode` a partir de la URL definida en `datos.tex`. Las figuras experimentales son copias de los [PDF originales de MATLAB](../../matlab/resultados_matlab/).
