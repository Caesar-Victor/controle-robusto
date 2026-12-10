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