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