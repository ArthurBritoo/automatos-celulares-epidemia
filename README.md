# AutÃ´matos celulares epidÃªmicos SIR/SEIR e dimensÃ£o de similaridade

Entrega final de **14028 â€“ Cellular Automata (2026.2, UFRPE)**, tambÃ©m vÃ¡lida como
entrega Ãºnica para **Epidemiologia**: modelos dos capÃ­tulos 1 e 2 de
Keeling & Rohani (*Modeling Infectious Diseases in Humans and Animals*, 2008)
implementados como autÃ´matos celulares estocÃ¡sticos, com anÃ¡lise fractal
(dimensÃ£o de similaridade / box-counting).

- ðŸ“„ Artigo (formato *Scientific Reports*): [`artigo/artigo.tex`](artigo/artigo.tex)
- ðŸ¤– Prompts de IA utilizados: [`PROMPT_IA.md`](PROMPT_IA.md)

## O que o cÃ³digo faz

| MÃ³dulo | ConteÃºdo |
|---|---|
| `ca_epidemia/automato.py` | AC estocÃ¡stico SIR/SEIR numa rede LÃ—L (Moore ou von Neumann, contorno periÃ³dico), com demografia, importaÃ§Ã£o de casos e parÃ¢metro de mistura global Îµ (Îµ = 0: AC local; Îµ = 1: campo mÃ©dio) |
| `ca_epidemia/edo.py` | EDOs SIR/SEIR com e sem demografia, relaÃ§Ã£o do tamanho final, equilÃ­brio endÃªmico, perÃ­odo das oscilaÃ§Ãµes amortecidas |
| `ca_epidemia/fractal.py` | AutÃ´matos elementares de Wolfram (ex.: Regra 90 â†’ Sierpinski), dimensÃ£o de similaridade e box-counting |
| `experimentos.py` | Reproduz todas as figuras (`figuras/`) e nÃºmeros (`resultados/resultados.json`) do artigo |

## Como rodar

```bash
pip install -r requirements.txt
python experimentos.py      # alguns minutos; gera figuras/ e resultados/
```

Uso mÃ­nimo:

```python
from ca_epidemia import AutomatoEpidemico, ParametrosAC
p = ParametrosAC.p_para_R0(3.0, gamma=0.1)          # R0 de campo mÃ©dio = 3
ac = AutomatoEpidemico(200, ParametrosAC(p=p, gamma=0.1, epsilon=0.0), seed=1)
ac.semear(10)
historico, _ = ac.rodar(2000)                       # fraÃ§Ãµes S, E, I, R por passo
```

## Compilar o artigo

```bash
cd artigo && pdflatex artigo && pdflatex artigo
```

ou, no Overleaf, envie `artigo/artigo.tex` e as figuras `figuras/*.pdf` (o `\graphicspath` procura em `../figuras/` e em `figuras/`).

## LicenÃ§a

MIT.
