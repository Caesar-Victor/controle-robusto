# Códigos MATLAB — Estabilidade Robusta com Variáveis de Folga e ROLMIP

**Disciplina:** PTC5920 - Controle de Sistemas Dinâmicos via Otimização  
**Ferramentas:** YALMIP (`sdpvar`, `blkvar`, `optimize`), ROLMIP (`rolmipvar`) e SeDuMi

---

## 1. Estabilidade Robusta com Variáveis de Folga — Implementação Manual (`estabilidadeRobusta.m`)

Certifica a estabilidade Hurwitz robusta de um sistema contínuo politópico $\dot{x}(t) = A(\alpha)x(t)$, $\alpha \in \Lambda_N$, utilizando matriz de Lyapunov dependente de parâmetros afim $P(\alpha) = \sum_{k=1}^{N}\alpha_k P_k$ e variáveis de folga afins $X_1(\alpha) = \sum_{k=1}^{N}\alpha_k X_{1k}$ e $X_2(\alpha) = \sum_{k=1}^{N}\alpha_k X_{2k}$ (Lema de Finsler).

As condições LMIs são obtidas explicitamente impondo negatividade nos vértices ($k = 1, \dots, N$) e nas combinações cruzadas entre pares de vértices ($k < l$):

$$\begin{bmatrix} X_{1k}A_k + A_k^{\top}X_{1k}^{\top} & * \\ P_k + X_{2k}A_k - X_{1k}^{\top} & -X_{2k} - X_{2k}^{\top} \end{bmatrix} \le 0$$

$$\begin{bmatrix} X_{1k}A_l + A_l^{\top}X_{1k}^{\top} + X_{1l}A_k + A_k^{\top}X_{1l}^{\top} & * \\ P_k + P_l + X_{2k}A_l + X_{2l}A_k - X_{1k}^{\top} - X_{1l}^{\top} & -X_{2k} - X_{2k}^{\top} - X_{2l} - X_{2l}^{\top} \end{bmatrix} \le 0$$

```matlab
function out = estabilidadeRobusta(A)

N = numel(A);
nx = size(A{1},1);

% variaveis de otimizacao
for k = 1:N
    P{k} = sdpvar(nx,nx,'symmetric');
    X1{k} = sdpvar(nx,nx,'full');
    X2{k} = sdpvar(nx,nx,'full');
end

LMIs = [];

% condicao de positividade da P
for k = 1:N
    LMIs = [LMIs, P{k} >= 0];
end

% condicao de estabilidade dos vertices
for k = 1:N
    TT = blkvar;
    TT(1,1) = X1{k}*A{k} + A{k}'*X1{k}';
    TT(2,1) = P{k} + X2{k}*A{k} - X1{k}';
    TT(2,2) = - X2{k} - X2{k}';
    TT = sdpvar(TT);

    LMIs = [LMIs, TT <= 0];
end

% condicao para o produto 'cruzado' entre vertices
for k = 1:N-1
    for l = k+1:N
        TT = blkvar;
        TT(1,1) = X1{k}*A{l} + A{l}'*X1{k}' + X1{l}*A{k} + A{k}'*X1{l}';
        TT(2,1) = P{k} + P{l} + X2{k}*A{l} + X2{l}*A{k} - X1{k}' - X1{l}';
        TT(2,2) = - X2{k} - X2{k}' - X2{l} - X2{l}';
        TT = sdpvar(TT);

        LMIs = [LMIs, TT <= 0];
    end
end

sol = optimize(LMIs,0,sdpsettings('verbose',1,'solver','sedumi'));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;

for k = 1:N
    out.P{k} = double(P{k});
    out.X1{k} = double(X1{k});
    out.X2{k} = double(X2{k});
end

if out.res > 0
    out.feas = 1;
end
```

---

## 2. Estabilidade Robusta Polinomial via ROLMIP (`estabilidadeRobustaContinuoRolmip.m`)

Generaliza a condição do Lema de Finsler para variáveis polinomiais homogêneas de grau arbitrário $g$ em $\alpha \in \Lambda_N$ utilizando o pacote **ROLMIP** (*Robust LMI Parser*):

$$\begin{bmatrix} X_1(\alpha)A(\alpha) + A(\alpha)^{\top}X_1(\alpha)^{\top} & * \\ P(\alpha) + X_2(\alpha)A(\alpha) - X_1(\alpha)^{\top} & -X_2(\alpha) - X_2(\alpha)^{\top} \end{bmatrix} \le 0, \quad P(\alpha) = P(\alpha)^{\top} \ge 0$$

O parser realiza automaticamente a homogeneização e a extração das condições finitas de vértices e produtos cruzados para o grau $g$ especificado.

```matlab
function out = estabilidadeRobustaContinuoRolmip(A,g)

N = numel(A);
nx = size(A{1},1);

% converter matrizes para o ROLMIP
pA = rolmipvar(A,'A',N,1);

% declarar variaveis no ROLMIP
P = rolmipvar(nx,nx,'P','symmetric',N,g);
X1 = rolmipvar(nx,nx,'X1','full',N,g);
X2 = rolmipvar(nx,nx,'X2','full',N,g);

LMIs = P >= 0;

T11 = X1*pA + pA'*X1';
T21 = P + X2*pA - X1';
T22 = -X2 - X2';

TT = [T11 T21';
    T21 T22];

LMIs = [LMIs, TT <= 0];

sol = optimize(LMIs,0,sdpsettings('verbose',1,'solver','sedumi'));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;

out.P = double(P);
out.X1 = double(X1);
out.X2 = double(X2);

if out.res > 0
    out.feas = 1;
end
```

---

## 3. Script de Teste: Politopo Aleatório Estável com ROLMIP (`testeEstabilidadeRobusta.m`)

Gera um politopo contínuo de $n_x = 3$ estados e $N = 3$ vértices deslocados para o semiplano esquerdo aberto (garantindo que cada vértice $A_i$ seja Hurwitz estável) e testa a estabilidade robusta com variáveis polinomiais de grau $g = 2$ por meio da função `estabilidadeRobustaContinuoRolmip`.

```matlab
clearvars
clc

rng(985734980)

A{1} = randn(3,3);
A{2} = randn(3,3);
A{3} = randn(3,3);

aux = max(eig(A{1}));
A{1} = A{1} - 2*aux*eye(3);

aux = max(eig(A{2}));
A{2} = A{2} - 2*aux*eye(3);

aux = max(eig(A{3}));
A{3} = A{3} - 2*aux*eye(3);

out = estabilidadeRobustaContinuoRolmip(A,2)
```