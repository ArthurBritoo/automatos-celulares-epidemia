# Uso de IA neste trabalho

Disciplina 14028 – Cellular Automata (2026.2, UFRPE), entrega única com Epidemiologia.

- **Ferramenta:** Claude Code (modelo Claude Opus 5.5, Anthropic), usado como
  assistente de programação e de redação.
- **Período:** 07–08/12/2026.

Este arquivo tem duas partes:

1. **Prompt consolidado:** uma versão única e detalhada do pedido, escrita
   *depois* da sessão a partir das decisões tomadas nela. Serve para que
   qualquer pessoa reproduza o trabalho com uma IA. **Não é o texto literal
   enviado durante a sessão.**
2. **Registro da sessão:** o que foi de fato enviado à IA, as decisões do autor
   e as etapas de correção ao longo do processo.

---

## 1. Prompt consolidado (para reprodutibilidade)

> Quero um projeto em Python, com artigo científico em português no formato
> *Scientific Reports* (2 a 6 páginas, LaTeX), que sirva de entrega única para
> as disciplinas de Autômatos Celulares e de Epidemiologia.
>
> **Modelo.** Implemente os modelos SIR e SEIR dos capítulos 1 e 2 de Keeling &
> Rohani (*Modeling Infectious Diseases in Humans and Animals*, 2008) como um
> autômato celular estocástico numa rede quadrada L×L com contorno periódico e
> vizinhança de Moore (opção de von Neumann). Atualização síncrona; infecção com
> probabilidade 1−(1−p)^k para k vizinhos infecciosos; transições E→I e I→R com
> probabilidades σ e γ por passo; demografia opcional (morte com probabilidade
> μ, renascimento como suscetível) e importação opcional de casos.
>
> **Ponte com as EDOs.** Inclua um parâmetro ε que misture contato local e
> global, de modo que ε = 1 corresponda exatamente à mistura homogênea. Derive o
> β equivalente das EDOs a partir de p e converta probabilidades por passo em
> taxas, para comparar o autômato com as equações (tamanho final, equilíbrio
> endêmico, período das oscilações amortecidas).
>
> **Experimentos.** (1) SIR fechado com R0 = 3 para ε = 0; 0,1; 1, comparando
> pico, duração e tamanho final com a EDO; (2) tamanho final contra R0 de 0,5 a
> 6, para encontrar o limiar do autômato local e relacioná-lo à transmissibilidade
> por vizinho e à percolação; (3) SEIR com demografia, comparando o equilíbrio
> endêmico e o período das oscilações do autômato local e do homogêneo;
> (4) dimensão de similaridade: valide o método de contagem de caixas no
> triângulo de Sierpinski da Regra 90 (D = log 3/log 2) e meça D do conjunto de
> células já infectadas perto do limiar, comparando com 91/48 da percolação
> crítica.
>
> **Reprodutibilidade.** Sementes fixas; um único script que gere todas as
> figuras e um JSON com todos os números citados no artigo. Código organizado em
> pacote, README, requirements e licença MIT. Publique tudo num repositório
> público no meu GitHub e coloque o link no artigo.

---

## 2. Registro da sessão

### Pedido inicial

O enunciado da entrega final foi colado como primeiro prompt:

> *ENTREGAS FINAIS 2026.2 - 14028 - CELLULAR AUTOMATA - T01* [...]
> 1. Texto em formato científico (modelo Nature 'Scientific Report' ou Science)
> explicando por que seu código é relevante e para quê ele serve (min 2 páginas,
> max 6 páginas, colocar códigos-fonte em seu github e texto prompt IA que usou e
> colocar link de acesso no texto) [...]
> 3. Para quem quer fazer uma única entrega para as duas INdisciplinas
> Epidemiologia e Autômatos Celulares, basta que a implementação com um código de
> simulação epidemiológica com modelos do Capítulo 1 e 2 de [Keeling & Rohani]
> usando alguma dimensão de similaridade do Cap1 [...] e mencionar isso nas OBS
> da planilha de entrega.

### Decisões do autor

| Decisão | Escolha |
|---|---|
| Tema | Autômato celular epidêmico SIR/SEIR, como entrega única para Autômatos Celulares e Epidemiologia |
| Idioma do artigo | Português |
| Formato | Python + LaTeX |
| Autoria | Arthur de Brito Lima |
| Publicação | Criar o repositório no GitHub do autor (acesso liberado à IA) e publicar o código antes do artigo |
| Prazo | Publicar assim que possível, sem esperar o experimento mais lento |
| Arquivo de IA | Incluir um prompt consolidado e mais detalhado, além do registro da sessão |

As demais mensagens do autor foram curtas e operacionais: perguntas sobre o
andamento, a conexão com o GitHub e a publicação.

### Etapas e correções

1. Implementação do autômato, das EDOs e da análise fractal; calibração dos
   parâmetros com simulações exploratórias.
2. **Fig. 2 vazia:** a epidemia semeada por uma única célula se extinguia logo
   no início. A semente passou a ser um bloco 3×3.
3. **Fig. 1 cortada:** o eixo do tempo terminava antes do fim da epidemia local
   (cerca de 1600 passos) e foi ampliado.
4. **Experimento 4 lento (mais de 20 min):** reescrito para parar quando o
   aglomerado toca a borda, o que também evita que ele dê a volta pelo contorno
   periódico. Passou a levar segundos.
5. **Dimensão fractal enviesada:** a primeira medida deu D = 1,50 para a
   Regra 90 (teoria: 1,585) e 1,90 para um aglomerado cheio (esperado: perto de 2). Com a
   escolha correta das escalas e de uma janela central, os valores passaram a
   1,5850 e 1,999. Perto do limiar, o resultado foi 1,897, compatível com 91/48.
6. **Período das oscilações:** acrescentada a medida direta (1415 passos no
   autômato local, contra 280 na EDO, igual à fórmula analítica).
7. **PDF:** um erro no preâmbulo gerou uma página em branco e títulos em inglês.
   Depois de corrigido, o artigo ficou com 5 páginas.

### Responsabilidade

A IA escreveu o código e o rascunho do texto. Todos os números do artigo saem de
`resultados/resultados.json`, gerado por `python experimentos.py`. O autor é
responsável pela revisão do código, dos resultados e do texto.
