# Melhorias possíveis — controle robusto LPV-H∞ de robô móvel

## A. Problemas encontrados na reprodução (corrigir primeiro)

1. **Vértices idênticos (θ=0 e θ=2π).** B(0)=B(2π), logo as LMIs dos dois vértices são iguais.
   K1 e K2 ficam livres e independentes (‖K1‖≈25 vs ‖K2‖≈983). Além disso, K(θ) salta de K2 para K1
   quando θ dá a volta, embora seja o mesmo estado físico.
   Correção: agendar em (cosθ, sinθ). J é afim nesses dois termos, então 4 vértices (±1,±1) cobrem o círculo.
2. **Termos cruzados não certificados.** Com K=ΣρjKj e B=ΣρiBi, a malha fechada é ΣΣ ρiρj (A+BiKj).
   Impor LMI só em (i,i) não garante nada entre vértices.
   Correção: Tii<0 e Tij+Tji<0 (i<j), com X comum.
3. **θ estimado por atan(dy/dx).** Só devolve (−π/2, π/2) e perde o quadrante. Em metade do círculo, θ erra por π
   e J troca de sinal. Pior: o *mesmo* θ errado é usado na planta (`robotmodel`).
   Correção: integrar θ como 5º estado, com θ̇ = (−ẋ sinθ + ẏ cosθ)/d (restrição não holonômica).
   O controlador usa o θ do estado (ou atan2 + mod 2π se só houver velocidade).
4. **ω=θ̇=1 fixo na matriz A** (dJ·J⁻¹ = ω·Rot90). Na prática ω varia, principalmente no transitório.
   Verificar a robustez para ω∈[−3,3] ou incluí-lo como parâmetro (vértices em ω).
5. **Convenção de sinal.** Com e=q_d−q, vale M2 ë+V2 ė = −u, então B_real = −B_artigo.
   Por isso o controlador usa u=−Kx com B_artigo. Documentar isso no texto.
   (A(2,1)=F−I do código coincide com a dinâmica derivada, ou seja, o sinal de dJJ⁻¹ da Eq. 18 do artigo parece trocado.)
6. **`polos.m` e `ganhos.m` dependem de variáveis de outro script** (A, B1, alpha…).
   Transformar em funções ou chamá-los a partir de um script mestre.
7. `feasp` devolve o centro analítico, não um ponto ótimo. Usar objetivo explícito (min γ, depois min ‖K‖).

## B. Correções no main.tex

- Eq. de A(θ): aparece `J^{-1}f` com **f nunca definido** (deveria ser \dot J).
- B(θ): o artigo usa J·M1⁻¹; o texto tem só J⁻¹.
- "\dot q = S(q)\dot v" deve ser \dot q = S(q) v, e "M1 \ddot v = τ" deve ser M1 \dot v = τ.
- O termo de restrição é A(q)λ (o texto usa A^T).
- Falta `\bibliography`/`thebibliography`; o artigo e o toolbox não estão citados.
- Faltam as figuras pedidas pelo professor: **sinal de controle (τ)**, erro vs tempo, polos vs θ.
- Explicar *como* as inconsistências foram identificadas (modo Step, sinais intermediários, qual saída divergia).
- Explicar o critério de ponderação: custo quadrático em u (R_u) conflita com H∞;
  justificar a alternativa (restrição/minimização de ‖K‖ via LMI convexa).
- A afirmação de que a diferença K1/K2 vem de "assimetria numérica" não se sustenta: vem do item A.1.
- Nomes de imagem com espaços (`bloco da planta.png`) atrapalham em alguns sistemas; renomear.
- Revisar: a correção de θ com atan resolve só o caso dx≈0; não resolve o quadrante.

## C. Melhorias de projeto (ordenadas por custo/benefício)

1. Agendamento em (cosθ,sinθ) com polígono circunscrito (4 vértices; 8 para menos conservadorismo).
2. LMIs com termos cruzados (item A.2) + verificação por varredura de θ e ω (autovalores e ‖T_wz‖∞).
3. Minimizar o esforço de controle de forma convexa: X ≥ ηI e [tI H; Hᵀ I] ≥ 0 ⇒ σmax(K)² ≤ t/η²;
   min γ, depois min t com γ ≤ (1+folga)γ*. Alternativa: norma L1 dos elementos de K (plano do projeto).
4. Mudança de coordenadas para o referencial do robô, e_b = Rot(−θ)e. Aí B vira constante
   e o único parâmetro restante é ω (menos vértices, menos conservadorismo).
5. Região LMI completa (D-estabilidade): faixa −β<Re<−α e/ou disco, para limitar K e a rapidez dos polos.
6. Saturação de torque e verificação do pior caso de τ; opcionalmente restrição de torque nas LMIs.
7. Condição inicial realista (θ0, velocidade nula) e referência com mais curvatura (elipse, lemniscata, rampa de velocidade).
8. Ruído de medição e derivada numérica: avaliar o efeito do bloco Derivative; usar velocidades medidas.
9. Variáveis de folga de Finsler (aula `relaxacao`) para reduzir conservadorismo, com ganho a partir de X comum.
10. Estados do modelo: usar θ medido como parâmetro variante com taxa limitada (aula `variantes`)
    e Lyapunov afim P(α), em vez de estabilidade quadrática.

## D. Métricas para comparar artigo × melhorado

- máx Re(λ) em varredura de θ e ω (deve ser < −α)
- ‖K‖ máximo e |τ| máximo
- erro de rastreamento RMS e máximo (após transitório)
- γ garantido vs ‖T_wz‖∞ medido nos pontos da varredura
- continuidade de K(θ) ao cruzar θ=2π