# Motor Elétrico de Corrente Contínua — EDO Linear de 2ª Ordem

Projeto de Aplicação de Equações Diferenciais Lineares — **Tema 5**
Cálculo III · Engenharia da Computação · CESUPA · Profa. Suzane Alfaia Dias · 2026

## Pergunta de investigação

> Como a tensão aplicada e o coeficiente de atrito viscoso alteram a velocidade angular de regime e o tempo que o motor leva para entrar e permanecer na faixa de ±2% dessa velocidade?

## Modelo

| Parte | Equação |
|---|---|
| Elétrica (Kirchhoff) | `L·i' + R·i + K·ω = V` |
| Mecânica (Newton, rotação) | `J·ω' + b·ω = K·i` |

Para eliminar a corrente, isola-se `i = (Jω' + bω)/K` na equação mecânica, deriva-se essa expressão e substitui-se na equação elétrica:

```
(LJ)·ω'' + (Lb + RJ)·ω' + (Rb + K²)·ω = K·V        ω(0) = 0,  ω'(0) = 0
```

Com os parâmetros base, a solução é:

```
ω(t) = 1,1988 − 1,4991·e^(−2,0025 t) + 0,3003·e^(−9,9975 t)   [rad/s]
```

### Parâmetros (University of Michigan — CTMS, *DC Motor Speed*)

| Símbolo | Significado | Valor |
|---|---|---|
| `J` | inércia do rotor | 0,01 kg·m² |
| `b` | atrito viscoso | 0,1 N·m·s/rad |
| `K` | constante de torque / FCEM | 0,01 N·m/A |
| `R` | resistência da armadura | 1 Ω |
| `L` | indutância da armadura | 0,5 H |
| `V` | tensão aplicada (degrau) | 12 V |

## Como executar

Requisitos: Python 3.9 ou mais recente.

```bash
pip install -r requirements.txt
python motor_cc.py
```

O script:

1. avalia a **solução analítica** (trata raízes reais distintas, repetidas e complexas);
2. resolve **numericamente o sistema original acoplado (i, ω)** com `scipy.integrate.solve_ivp` (método **RK45**, Runge–Kutta 4(5) de Dormand–Prince);
3. compara as duas soluções e verifica o resíduo da EDO;
4. simula os cenários de tensão (6, 12 e 24 V) e de atrito (0,05; 0,1 e 0,2 N·m·s/rad);
5. imprime a tabela de métricas e salva os gráficos em `figuras/`.

Para testar outros valores, altere o dicionário `BASE` no início de `motor_cc.py`.

## Principais resultados

| Cenário | Raízes | ω regime (rad/s) | t₂% (s) |
|---|---|---|---|
| V = 6 V | −2,00; −10,00 | 0,599 | 2,07 |
| V = 12 V | −2,00; −10,00 | 1,199 | 2,07 |
| V = 24 V | −2,00; −10,00 | 2,398 | 2,07 |
| b = 0,05 | −2,01; −4,99 | 2,395 | 2,21 |
| b = 0,20 | −2,00; −20,00 | 0,600 | 2,01 |

- **Tensão:** só escala a velocidade final (ω ∝ V). As raízes não mudam, então o tempo de resposta também não muda.
- **Atrito:** a velocidade final cai aproximadamente com 1/b. O tempo varia pouco, porque o atrito só desloca a raiz rápida (≈ −b/J). A raiz lenta (≈ −R/L) domina a resposta.
- Erro máximo entre a solução analítica e a numérica: cerca de 3×10⁻¹⁰ rad/s.

## Estrutura

```
.
├── motor_cc.py           # modelo, solução analítica, numérica, cenários e gráficos
├── requirements.txt
├── figuras/              # gráficos gerados pelo script
└── relatorio/
    ├── relatorio.tex     # fonte LaTeX do relatório
    └── relatorio.pdf     # relatório final
```

Para recompilar o relatório: `cd relatorio && pdflatex relatorio.tex` (rode duas vezes para atualizar as referências cruzadas).
