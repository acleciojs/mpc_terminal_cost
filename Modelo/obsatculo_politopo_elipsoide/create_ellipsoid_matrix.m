function Q = create_ellipsoid_matrix(R_BI, rx, ry, h)
% Cria a matriz de forma do elipsoide Q = R_BI * D * R_BI'
%
% Parâmetros:
% R_BI : matriz (3x3) - Matriz de rotação do corpo para o frame inercial
% rx, ry, h : escalares - Dimensões do elipsoide
%
% Retorna:
% Q : matriz (3x3) - Matriz de forma do elipsoide

    D = diag([rx^2, ry^2, h^2]);
    Q = R_BI * D * R_BI';
end