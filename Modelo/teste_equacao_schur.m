%% Definir matrizes fixas R e Q (mesma dimensão para testar a condição)
n = 10; % exemplo: igualar as dimensões
diag_R = 0.1 * ones(1,n);          
diag_Q = 5  * ones(1,n);   
h = 0.01;
Rfix = diag(diag_R);   % n x n
Qfix = diag(diag_Q);   % n x n
Ifix = eye(size(Rfix));
%% Matriz da condição
M = Rfix - 0.25 * inv(Qfix)

%% Teste de definitude positiva
eigVals = eig(M);
disp('Autovalores de Q - 0.25*inv(R):');
disp(eigVals);

if all(eigVals > 0)
    disp('? Condição satisfeita: matriz é definida positiva.');
else
    disp('? Condição não satisfeita: matriz não é definida positiva.');
end


