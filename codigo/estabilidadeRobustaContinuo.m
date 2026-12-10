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