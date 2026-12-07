# Autômatos celulares epidêmicos SIR/SEIR e dimensão de similaridade

Entrega final de **14028 – Cellular Automata (2026.2, UFRPE)**, também válida como
entrega única para **Epidemiologia**: modelos dos capítulos 1 e 2 de
Keeling & Rohani (*Modeling Infectious Diseases in Humans and Animals*, 2008)
implementados como autômatos celulares estocásticos, com análise fractal
(dimensão de similaridade / box-counting).

- 📄 Artigo (formato *Scientific Reports*, 5 páginas): [`artigo/artigo.pdf`](artigo/artigo.pdf) — fonte LaTeX em [`artigo/artigo.tex`](artigo/artigo.tex)
- 🤖 Prompts de IA utilizados: [`PROMPT_IA.md`](PROMPT_IA.md)

## O que o código faz

| Módulo | Conteúdo |
|---|---|
| `ca_epidemia/automato.py` | AC estocástico SIR/SEIR numa rede L×L (Moore ou von Neumann, contorno periódico), com demografia, importação de casos e parâmetro de mistura global ε (ε = 0: AC local; ε = 1: campo médio) |
| `ca_epidemia/edo.py` | EDOs SIR/SEIR com e sem demografia, relação do tamanho final, equilíbrio endêmico, período das oscilações amortecidas |
| `ca_epidemia/fractal.py` | Autômatos elementares de Wolfram (ex.: Regra 90 → Sierpinski), dimensão de similaridade e box-counting |
| `experimentos.py` | Reproduz todas as figuras (`figuras/`) e números (`resultados/resultados.json`) do artigo |

## Como rodar

```bash
pip install -r requirements.txt
python experimentos.py      # alguns minutos; gera figuras/ e resultados/
```

Uso mínimo:

```python
from ca_epidemia import AutomatoEpidemico, ParametrosAC
p = ParametrosAC.p_para_R0(3.0, gamma=0.1)          # R0 de campo médio = 3
ac = AutomatoEpidemico(200, ParametrosAC(p=p, gamma=0.1, epsilon=0.0), seed=1)
ac.semear(10)
historico, _ = ac.rodar(2000)                       # frações S, E, I, R por passo
```

## Compilar o artigo

```bash
cd artigo && pdflatex artigo && pdflatex artigo
```

ou, no Overleaf, envie `artigo/artigo.tex` e as figuras `figuras/*.pdf` (o `\graphicspath` procura em `../figuras/` e em `figuras/`).

## Licença

MIT.
