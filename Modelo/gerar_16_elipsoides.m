function ellipsoides = gerar_16_elipsoides()
    rng(0); % para reprodutibilidade

    N = 16; % número de elipsoides
    ellipsoides = cell(N,1);

    % === Gerar elipsoides aleatórios ===
    for i = 1:N
        C = 10*rand(3,1) - 5;             % centro em [-5,5]
        a = 0.5 + 2*rand(3,1);            % semi-eixos entre [0.5,2.5]
        
        % gerar matriz de rotação aleatória
        theta = 2*pi*rand; 
        phi = 2*pi*rand; 
        psi = 2*pi*rand; 
        R = eul2rotm([theta phi psi]);   % rotação aleatória

        ellipsoides{i}.C = C;
        ellipsoides{i}.a = a;
        ellipsoides{i}.R = R;
    end

    % === Plotar todos ===
    figure; hold on; axis equal; grid on;
    xlabel('X'); ylabel('Y'); zlabel('Z');
    colors = lines(N);
    for i = 1:N
        plot_elipsoide(ellipsoides{i}.C, ellipsoides{i}.a, ellipsoides{i}.R, colors(i,:));
    end
    title('16 Elipsoides Aleatórios');

    % === Testar distância aproximada entre alguns pares ===
    fprintf('Distâncias aproximadas:\n');
    for i = 1:N-1
        for j = i+1:N
            d = ellipsoid_distance(ellipsoides{i}.a, ellipsoides{j}.a, ...
                                   ellipsoides{i}.C, ellipsoides{j}.C, ...
                                   ellipsoides{i}.R, ellipsoides{j}.R);
            fprintf('Elipsoide %d - Elipsoide %d: %.3f\n', i,j,d);
        end
    end
end

% ============================================================
% Função de plotagem de elipsoide
function plot_elipsoide(C, a, R, cor)
    [x,y,z] = sphere(20);
    XYZ = [a(1)*x(:), a(2)*y(:), a(3)*z(:)]';
    XYZ = R*XYZ + C;
    X = reshape(XYZ(1,:), size(x));
    Y = reshape(XYZ(2,:), size(y));
    Z = reshape(XYZ(3,:), size(z));
    surf(X,Y,Z,'FaceAlpha',0.3,'EdgeColor','none','FaceColor',cor);
end

% ============================================================
% Função distância aproximada

