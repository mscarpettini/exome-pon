# Inicio rápido

Usá `exome-pon` para elegir controles con un perfil técnico parecido al de tu exoma y comparar qué pasa al agregar perfiles sintéticos al panel. La demo usa datos ficticios y corre localmente con Python 3.10 o posterior.

Ejecutá estos comandos desde la raíz del repositorio.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
bash example/run.sh
```

Abrí `demo/fft_corr_mid.tsv` y `demo/pearson.tsv`. El primer criterio elige **SHIFT y CLOSE**. El segundo elige **CLOSE y OTHER**. SHIFT reproduce el espectro del caso porque su patrón está desplazado tres intervalos. En `demo/enriched/` están los dos perfiles generados a partir de SHIFT y CLOSE y el manifiesto con los donantes, las semillas y las versiones. La última línea de la demo verifica los dos rankings y los 100 conteos contra la implementación de la tesis.

Para reproducir la validación con las mismas versiones de Python, NumPy, SciPy y pytest, seguí los pasos de Conda desde un clon limpio. [Instrucciones de validación](../README.md#reproduce-the-numerical-validation)

Para usar muestras propias, reemplazá la consulta y el manifiesto del ejemplo por tus archivos. El manifiesto tiene dos columnas separadas por tabuladores, `sample_id` y `path`. Usá TSV de GATK con el nombre de muestra en `@RG`, el diccionario `@SQ` y la misma grilla ordenada en todos los archivos. Excluí otras bibliotecas o réplicas de la misma persona antes de seleccionar controles. [Manifiesto de ejemplo](../example/controls.tsv)

```sh
exome-pon select --query caso.counts.tsv --controls controles.tsv --k 20 --out salida/panel.tsv
exome-pon enrich --panel salida/panel.tsv --n-synthetic 10 --seed 2026 --out salida/enriquecido
```

El número de controles y perfiles es ilustrativo. Para comparar paneles, procesá el mismo caso reservado con un modelo entrenado sobre los controles seleccionados y otro sobre esos controles más los sintéticos. Un aumento de concordancia con otro modelo mide acuerdo entre llamados. Para estimar sensibilidad hacen falta eventos confirmados. [Método](method.md) · [Receta de GATK](gcnv.md)
