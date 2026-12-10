function out = controladorPDC(A,B,options)

arguments
    A
    B
    options.decayRate = 0;
    options.solver = 'sedumi'
    options.verbose = 1
end

rules = numel(A);
nx = size(A{1},1);
nu = size(B{2},2);

alpha = options.decayRate;

% variaveis de decisao
W = sdpvar(nx,nx,'symmetric');

Z = cell(1,rules);
for k = 1:rules
    Z{k} = sdpvar(nu,nx,'full');
end

LMIs = W >= 0;

for k = 1:rules
    aux = A{k}*W + B{k}*Z{k};
    LMIs = [LMIs, aux + aux' + 2*alpha*W <= 0];
end

for k = 1:rules-1
    for j = k+1:rules
        aux = A{k}*W + A{j}*W + B{k}*Z{j} + B{j}*Z{k};
        LMIs = [LMIs, aux + aux' + 4*alpha*W <= 0];
    end
end

sol = optimize(LMIs,0,sdpsettings('solver',options.solver,'verbose',options.verbose));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;

out.W = double(W);

for k = 1:rules
    out.K{k} = double(Z{k})/double(W);
end

if out.res > 0
    out.feas = 1;
end