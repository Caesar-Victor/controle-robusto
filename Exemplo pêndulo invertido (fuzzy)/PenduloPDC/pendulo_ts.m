function [A, B, etaLim] = pendulo_ts(par)
%PENDULO_TS Vértices do modelo TS (não linearidade de setor) do pêndulo
%   [A, B, etaLim] = pendulo_ts(par) retorna as células A{i}, B{i},
%   i = 1,...,16, do modelo
%
%       dx/dt = sum_i h_i(x) (A{i} x + B{i} u),
%
%   exato em Omega = {|x3| <= thMax, |x4| <= wMax}, com par definido em
%   pendulo_parametros.m.
%
%   Variáveis premissa:
%       eta1 = 1/Delta(x3),  Delta = (M+m)(I+m l^2) - m^2 l^2 cos^2(x3)
%       eta2 = cos(x3)
%       eta3 = sin(x3)/x3
%       eta4 = x4 sin(x3)
%   etaLim(j,:) = [min max] de eta_j em Omega.
%
%   Ordenação das regras (a mesma usada em ts_pertinencias.m):
%       i = 1 + 8*i1 + 4*i2 + 2*i3 + i4,  i_j in {0,1},
%   em que i_j = 0 corresponde a eta_j no mínimo e i_j = 1 no máximo.

M = par(1); m = par(2); b = par(3); l = par(4); I = par(5); g = par(6);
thMax = par(7); wMax = par(8);
J = I + m*l^2;

etaLim = [1/((M+m)*J - (m*l*cos(thMax))^2),  1/((M+m)*J - (m*l)^2);
          cos(thMax),                        1;
          sin(thMax)/thMax,                  1;
          -wMax*sin(thMax),                  wMax*sin(thMax)];

nP = size(etaLim,1);
r  = 2^nP;
A  = cell(1,r);
B  = cell(1,r);
for i = 1:r
    ij = bitget(i-1, nP:-1:1);             % [i1 i2 i3 i4]
    e  = zeros(nP,1);
    for j = 1:nP
        e(j) = etaLim(j, ij(j)+1);
    end
    A{i} = [0  1            0                         0;
            0 -b*J*e(1)    -m^2*l^2*g*e(1)*e(2)*e(3)  J*m*l*e(1)*e(4);
            0  0            0                         1;
            0  b*m*l*e(1)*e(2)  (M+m)*m*g*l*e(1)*e(3) -m^2*l^2*e(1)*e(2)*e(4)];
    B{i} = [0; J*e(1); 0; -m*l*e(1)*e(2)];
end
end
