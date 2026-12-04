# Autômato Celular Tumoral

Simulação do crescimento tumoral em uma grade bidimensional usando um autômato celular. Cada célula pode estar vazia, proliferativa ou necrótica, e sua evolução depende das oito células ao redor (vizinhança de Moore).

O projeto implementa separadamente as regras biológicas e o motor da simulação, permitindo alterar parâmetros como probabilidade de proliferação e limite de necrose.

## Uso

Requisitos: Python, NumPy e Matplotlib.

```powershell
py -m venv env
.\env\Scripts\Activate.ps1
python -m pip install numpy matplotlib
python Automato_Tumoral.py
```

## Experimentos

O projeto inclui scripts para análises adicionais:

- `experimentos.py`: evolução temporal, diferentes sementes e métricas dos resultados.
- `experimentos2.py`: tamanho da grade, vazios aprisionados e análise de sensibilidade.

```powershell
python experimentos.py
python experimentos2.py
```

Os resultados são exibidos no terminal e também podem ser exportados em arquivos JSON e gráficos na pasta `fig/`.
