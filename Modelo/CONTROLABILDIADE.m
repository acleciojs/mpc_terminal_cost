
clear all
x = rand(28,1);
R = {eye(3),eye(3),eye(3),eye(3),eye(3)};
[A,B] = Linear_AB(x,R);
n = 20; % Número de estados
C = []; % Inicializa a matriz de controlabilidade

for i = 0:n-1
    C = [C, A^i * B]; % Concatena colunas
end

rank(C)
