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