# Códigos MATLAB — Análise de Estabilidade e Normas ($\mathcal{H}_2$ e $\mathcal{H}_\infty$) via LMIs
**Disciplina:** PTC5920 - Controle de Sistemas Dinâmicos via Otimização  
**Ferramentas:** YALMIP (`sdpvar`, `optimize`) e SeDuMi

---

## 1. Estabilidade de Sistemas Discretos Precisos (`estabilidadeDiscreto.m`)

Verifica a estabilidade assintótica (Schur) de um sistema linear discreto no tempo $x(k+1) = Ax(k)$ por meio da desigualdade de Lyapunov discreta $A^{\top}PA - P \le 0$, com $P = P^{\top} \ge 0$.

```matlab
function out = estabilidadeDiscreto(A)

nx = size(A,1);

% declaracao das variaveis de otimizacao
P = sdpvar(nx,nx,'symmetric');

% declaracao das LMIs
LMIs = [];

LMIs = [LMIs, P >= 0];

LMIs = [LMIs, A'*P*A - P <= 0];

% resolucao

sol = optimize(LMIs,0,sdpsettings('verbose',1,'solver','sedumi'));

out.sol = sol;
out.residuo = min(checkset(LMIs));
out.P = value(P);
```

---

## 2. Estabilidade Robusta de Sistemas Contínuos Politópicos (`estabilidadeRobustaContinuo.m`)

Certifica a estabilidade quadrática (Hurwitz) de um sistema contínuo incerto politópico $\dot{x}(t) = A(\alpha)x(t)$, com vértices $A_k$, buscando uma matriz de Lyapunov comum $P = P^{\top} \ge 0$ tal que $A_k^{\top}P + PA_k \le 0$ para todo $k = 1, \dots, N$.

```matlab
function out = estabilidadeRobustaContinuo(A)

N = numel(A);
nx = size(A{1},1);

% declaracao das variaveis de otimizacao
P = sdpvar(nx,nx,'symmetric');

% declaracao das LMIs
LMIs = [];

LMIs = [LMIs, P >= 0];

for k = 1:N
    LMIs = [LMIs, A{k}'*P + P*A{k} <= 0];
end

% resolucao

sol = optimize(LMIs,0,sdpsettings('verbose',1,'solver','sedumi'));

out.sol = sol;
out.residuo = min(checkset(LMIs));
out.P = value(P);
```

---

## 3. Cálculo da Norma $\mathcal{H}_\infty$ Contínua (`normaHinfContinuo.m`)

Calcula ou certifica um limitante superior $\gamma$ para a norma $\mathcal{H}_\infty$ de um sistema LTI contínuo $(A, B, C, D)$ utilizando o *Bounded Real Lemma* na forma:
$$\begin{bmatrix} A^{\top}P + PA + C^{\top}C & PB + C^{\top}D \\ B^{\top}P + D^{\top}C & D^{\top}D - \gamma^2 I \end{bmatrix} \le 0, \quad P = P^{\top} \ge 0$$
Se `options.gamma` for omitido (ou igual a `0`), a rotina minimiza $\gamma^2$; caso contrário, realiza um teste de factibilidade para o valor fornecido.

```matlab
function out = normaHinfContinuo(A,B,C,D,options)

arguments
    A
    B
    C
    D
    options.gamma = 0;
end

nx = size(A,1);
nw = size(B,2);

% declaracao das variaveis de otimizacao
P = sdpvar(nx,nx,'symmetric');

if options.gamma == 0
    gamma = sdpvar;
else
    gamma = options.gamma*options.gamma;
end

% declaracao das LMIs
LMIs = [];

LMIs = [LMIs, P >= 0];

T11 = A'*P + P*A + C'*C;
T21 = B'*P + D'*C;
T22 = D'*D - gamma*eye(nw);

T = [T11 T21';
    T21 T22];

LMIs = [LMIs, T <= 0];

% resolucao

sol = optimize(LMIs,gamma,sdpsettings('verbose',1,'solver','sedumi'));

out.sol = sol;
out.residuo = min(checkset(LMIs));
out.P = value(P);
out.gamma = sqrt(value(gamma));
```

---

## 4. Custo Garantido $\mathcal{H}_2$ para Sistemas Contínuos Politópicos (`custoH2Continuo.m`)

Calcula ou certifica um limitante superior $\mu$ (custo garantido $\mathcal{H}_2$) para um sistema contínuo com incerteza politópica $(A_k, B_k, C_k)$ via estabilidade quadrática (gramiano de observabilidade e complemento de Schur):
$$\mu^2 \ge \text{Tr}(X), \quad \begin{bmatrix} X & B_k^{\top}P \\ PB_k & P \end{bmatrix} \ge 0, \quad \begin{bmatrix} A_k^{\top}P + PA_k & C_k^{\top} \\ C_k & -I \end{bmatrix} \le 0, \quad P = P^{\top} \ge 0$$

```matlab
function out = custoH2Continuo(A,B,C,options)

arguments
    A
    B
    C
    options.mu = 0;
end

N = numel(A);
nx = size(A{1},1);
nw = size(B{1},2);
ny = size(C{1},1);

% declaracao das variaveis de otimizacao
P = sdpvar(nx,nx,'symmetric');
X = sdpvar(nw,nw,'symmetric');

if options.mu == 0
    mu = sdpvar;
else
    mu = options.mu*options.mu;
end

% declaracao das LMIs
LMIs = [];

LMIs = [LMIs, mu >= trace(X), P >= 0];

for k = 1:N
    TT = [X B{k}'*P;
        P*B{k} P];

    LMIs = [LMIs, TT >= 0];

    GG = [A{k}'*P+P*A{k} C{k}';
        C{k} -eye(ny)];

    LMIs = [LMIs, GG <= 0];
end

% resolucao

sol = optimize(LMIs,mu,sdpsettings('verbose',1,'solver','sedumi'));

out.sol = sol;
out.residuo = min(checkset(LMIs));
out.P = value(P);
out.X = value(X);
out.mu = sqrt(value(mu));
```

---

## 5. Script de Teste: Custo Garantido $\mathcal{H}_2$ vs. Varredura no Simplex (`testeCustoH2Continuo.m`)

Script que define um sistema politópico contínuo de $N = 2$ vértices, avalia a factibilidade do custo garantido $\mu = 2.679$ usando `custoH2Continuo` e compara o resultado com o pior caso da norma $\mathcal{H}_2$ (`norm(..., 2)`) obtido por meio de uma malha fina de $1000$ pontos sobre o simplex $\alpha_1 \in [0, 1]$, $\alpha_2 = 1 - \alpha_1$.

```matlab
A{1} = [-1 3;0 -1] - 1.5*eye(2);
A{2} = [-1 0;3 -1] - 1.5*eye(2);

rng(64364);
B{1} = randn(2,2);
B{2} = randn(2,2);

C{1} = randn(1,2);
C{2} = randn(1,2);

out = custoH2Continuo(A,B,C,"mu",2.679)
%%
a1 = linspace(0,1,1000);

aux = 0;
for k = 1:length(a1)
Aa = a1(k)*A{1} + (1 - a1(k))*A{2};
Ba = a1(k)*B{1} + (1 - a1(k))*B{2};
Ca = a1(k)*C{1} + (1 - a1(k))*C{2};
nn = norm(ss(Aa,Ba,Ca,zeros(1,2)),2);
if nn > aux
    aux = nn;
end
end

aux
```