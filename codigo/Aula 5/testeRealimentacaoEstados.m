%% LTI
clearvars
clc

A = randn(4);
B = randn(4,2);

out = sinteseControleContinuoEstados(A,B)

%% Robusto
% clearvars
% clc

rng(489759834)
for k = 1:4
    A{k} = randn(5);
    B{k} = [0 1+(2*rand(1)-1) 0;
        1+(2*rand(1)-1) 1+(2*rand(1)-1) 0;
        0 0 0;
        1+(2*rand(1)-1) 0 0;
        0 0 1+(2*rand(1)-1)];
end

out1 = sinteseControleContinuoEstadosRobusto(A,B)                  

%% Robusto Finsler
clearvars
clc

rng(489759834)
for k = 1:4
    A{k} = randn(5);
    B{k} = [0 1+(2*rand(1)-1) 0;
        1+(2*rand(1)-1) 1+(2*rand(1)-1) 0;
        0 0 0;
        1+(2*rand(1)-1) 0 0;
        0 0 1+(2*rand(1)-1)];
end

xi = .1;
out = sinteseControleContinuoEstadosRobustoFinsler(A,B,xi)                  