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