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