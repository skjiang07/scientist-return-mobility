# Historical prediction environment

The following list records the packages observed during analysis on Apple silicon. It combines packages from the statistical environment and the document authoring environment. The observed Pillow and ReportLab versions require different environments. To install the numerical replay, use [requirements.txt](requirements.txt). The installation uses Pillow 13.0.0 from the reference environment to meet the requirement of ReportLab 5.1.3. Neither library enters the model calculations. The package versions for the estimators are unchanged.

```text
# Observed environment Python 3.12.7 on macOS arm64
PyYAML==6.0.1
certifi==2026.7.22
charset-normalizer==3.5.1
contourpy==1.2.0
cycler==0.11.0
duckdb==1.5.6
fonttools==4.51.0
geopandas==1.1.4
idna==3.19
isal==1.9.1
joblib==1.4.2
kiwisolver==1.4.4
llvmlite==0.43.0
matplotlib==3.9.2
numba==0.60.0
numpy==1.26.4
packaging==24.1
pandas==2.2.2
patsy==0.5.6
pillow==10.4.0
pyarrow==16.1.0
pycountry==26.2.16
pymupdf==1.28.2
pyogrio==0.13.0
pyparsing==3.1.2
pyproj==3.7.2
python-dateutil==2.9.0.post0
pytz==2026.3.post1
reportlab==5.1.3
requests==2.34.2
scikit-learn==1.5.1
scipy==1.13.1
shapely==2.1.2
six==1.17.0
statsmodels==0.14.2
threadpoolctl==3.5.0
tzdata==2026.3
urllib3==2.7.0
zstandard==0.23.0
```
