clc
clear all
close all
opengl software


addpath('C:\Users\aclec\OneDrive\Documentos\casadi-3.7.1-windows64-matlab2018b')


import casadi.*
amost = 0.01;%amostragem
N = 100; % Horizonte de Prediï¿½ï¿½o
%paraemtros simbolicos

%estados

estados = 30;
entradas = 8;
estados_ua = 10;
U = SX.sym('U',entradas,N);
U_a = SX.sym('U_a',estados_ua,N);
X = SX.sym('X',estados,N+1);
X0 = SX.sym('X0',estados);
X_r = SX.sym('X_r',estados);
d0 = SX.sym('d0');

J = 0;
% InicializaÃ§Ã£o da matriz Q 30x30 com zeros
Q = zeros(7, 7);
xmin = -15;
xmax = 15;
ymin =-15;
ymax = 15;

Q = zeros(18, 18);
% ModificaÃ§Ã£o dos elementos da diagonal da matriz Q para o valor 20
Q(1, 1) = 60;  % x
Q(2, 2) = 60;  % y
Q(3, 3) = 100;  % z
Q(4, 4) = 15;  % vbx
Q(5, 5) = 15;  % vby
Q(6, 6) = 15;  % vbz
Q(7, 7) = 5;  % p
Q(8, 8) = 5;  % q
Q(9, 9) = 5;  % q
Q(10, 10) = 30;  % wa2
Q(11, 11) = 30;  % wa3
Q(12, 12) = 30;  % wa4
Q(13, 13) = 30;  % wa5
Q(14, 14) = 5;  % psiB
Q(15, 15) = 5;  % psia2
Q(17, 16) = 5;  % psia3
Q(17, 17) = 5;  % psia4
Q(18, 18) = 5;  % psia5
% InicializaÃ§09Ã£o da matriz R 8x8 com zeros
R = zeros(8, 8);

% ModificaÃ§Ã£o dos elementos da diagonal da matriz R para o valor 0.05

R(1, 1) = 0.1;  % f2
R(2, 2) = 0.1;  % f3
R(3, 3) = 0.1;  % f4
R(4, 4) = 0.1;  % f5
R(5, 5) = 0.5;  % tau2
R(6, 6) = 0.5;  % tau3
R(7, 7) = 0.5;  % tau4
R(8, 8) = 0.5;  % tau5


% Vetor dos estados de referencia

x_r(1) = 13;  % x
x_r(2) = 5 ;  % y
x_r(3) = 10;  % z

x_r(4) = 0;  % u
x_r(5) = 0;  % v
x_r(6) = 0;  % w

x_r(7) = 0;  % p
x_r(8) = 0;  % q
x_r(9) = 0;  % r

x_r(10) = 0; % w_alpha2
x_r(11) = 0; % w_alpha3
x_r(12) = 0; % w_alpha4
x_r(13) = 0; % w_alpha5

x_r(14) = deg2rad(0); % phi
x_r(15) = deg2rad(0); % theta
x_r(16) = deg2rad(0); % psi

x_r(17) = deg2rad(0); % alpha2
x_r(18) = deg2rad(0); % alpha3
x_r(19) = deg2rad(0); % alpha4
x_r(20) = deg2rad(0); % alpha5

x_r = Init(x_r);
%parametros inciais
% Inicializando o vetor x0_init com zeros
x0_init(1) = -4;  % x
x0_init(2) = -4;  % y
x0_init(3) = 0.1;  % z
x0_init(4) = 0;  % u
x0_init(5) = 0;  % v
x0_init(6) = 0;  % w
x0_init(7) = 0;  % p
x0_init(8) = 0;  % q
x0_init(9) = 0;  % r

x0_init(10) = 0; % w_alpha2
x0_init(11) = 0; % w_alpha3
x0_init(12) = 0; % w_alpha4
x0_init(13) = 0; % w_alpha5

x0_init(14) = deg2rad(0); % phi
x0_init(15) = deg2rad(0); % theta
x0_init(16) = deg2rad(0); % psi

x0_init(17) = deg2rad(0); % alpha2
x0_init(18) = deg2rad(0); % alpha3
x0_init(19) = deg2rad(0); % alpha4
x0_init(20) = deg2rad(0); % alpha5

% Tamanho do prédio
Lx = 4;  % comprimento em x
Ly = 3;  % comprimento em y
H  = 10; % altura

% Posição do centro
p = [0, 0, 5]; % exemplo: centro do prédio no ponto (x,y,z)


% Primeiro definimos para um prédio centrado na origem
A = [-1  0  0;   % x >= -Lx/2  -> -x <= Lx/2
      1  0  0;   % x <= Lx/2
      0 -1  0;   % y >= -Ly/2  -> -y <= Ly/2
      0  1  0;   % y <= Ly/2
      0  0 -1;   % z >= -H/2   -> -z <= H/2
      0  0  1];  % z <= H/2

b = [Lx/2; Lx/2; Ly/2; Ly/2; H/2; H/2];


b = b + A * p';  % desloca o poliedro para o centro p


x = [-Lx/2 Lx/2]; 
y = [-Ly/2 Ly/2]; 
z = [-H/2 H/2];


% Posição do centro
p1 = [5, 5, 5]; % exemplo: centro do prédio no ponto (x,y,z)
% Primeiro definimos para um prédio centrado na origem
A1 = [-1  0  0;   % x >= -Lx/2  -> -x <= Lx/2
      1  0  0;   % x <= Lx/2
      0 -1  0;   % y >= -Ly/2  -> -y <= Ly/2
      0  1  0;   % y <= Ly/2
      0  0 -1;   % z >= -H/2   -> -z <= H/2
      0  0  1];  % z <= H/2

b1 = [Lx/2; Lx/2; Ly/2; Ly/2; H/2; H/2];


b1 = b1 + A1 * p1';  % desloca o poliedro para o centro p


x1 = [-Lx/2 Lx/2]; 
y1 = [-Ly/2 Ly/2]; 
z1 = [-H/2 H/2];


x0 = Init(x0_init);
g = [X(:,1)-X0];
k1 = 1;
k2 = 1;
u_e = Equilibrio(x_r);
d01 = 6;
d02 = 4;
%[A,b] = generate_and_plot_prism_safe(xmin, xmax, ymin, ymax, 0, 2, x0(1), x0(2), x_r(1), x_r(2), d0);
%tanh(x-a_max).*tanh(-x+b_min)
obj = 0;
lambda = 100;
Kn = 10;
for k = 1:N
 %estados = [x,y,z,vx,vy,vz,p,q,r,omega2,omega3,omega4,omega5,phi_B,phi_a2,phi_a3,phi_a4,phi_a5;err_int];
%  x = X(1,k);
%  y = X(2,k);
%  z = X(3,k);

 z_max = 5;
% obj = lambda*(tanh(x-x_min)*tanh(-x+x_max)+1)*(tanh(y-y_min)*tanh(-y+y_max)+1)*(tanh(z-z_min)*tanh(-z+z_max)+1);
 phi_B  = Attitude_error(X(14:22,k),X_r(14:22),k1,k2);
 phi_a2 = Attitude_error(X(23:24,k),X_r(23:24),k1,k2);
 phi_a3 = Attitude_error(X(25:26,k),X_r(25:26),k1,k2);
 phi_a4 = Attitude_error(X(27:28,k),X_r(27:28),k1,k2);
 phi_a5 = Attitude_error(X(29:30,k),X_r(29:30),k1,k2);
    R_BI = [X(14,k),X(15,k),X(16,k);X(17,k),X(18,k),X(19,k);X(20,k),X(21,k),X(22,k)];
    rx = 1; ry = 2; h = 0.5;
    xi =[X(1,k);X(2,k);X(3,k)];
    Q_b = create_ellipsoid_matrix(R_BI, rx, ry, h);
 delta_val = delta_function(xi, Q_b, A, b);
  delta_val_1 = delta_function(xi, Q_b, A1, b1);
%  for l = 1:16
%  phi_l = phi_l+Funcao_penalidade(X(1:3,k),X(14:22,k),l)^2;
%  end
 x_ = [X(1:13,k)-X_r(1:13);phi_B; phi_a2; phi_a3;phi_a4; phi_a5];
% dxy = sqrt((X(1:2,k)-X_r(1:2))'*(X(1:2,k)-X_r(1:2)));
% 
% y1 = lambda*0.5*(tanh(-dxy + d01)+1);
% y2 = lambda*0.5*(tanh(dxy - d02)+1);
%y2*(X(3,k)-z_max)'*(X(3,k)-z_max)+y1*(X(3,k)-X_r(3))'*(X(3,k)-X_r(3))
 J = J+(x_)'*Q*(x_) +  (U(:,k)-u_e)'*R*(U(:,k)-u_e)+Kn*delta_val^2+Kn*delta_val_1^2;

 g = [g;X(:,k+1)- simplify(IntegrationEuler(X(:,k),U(:,k),amost))];

end

opt_variables = [reshape(X,estados*(N+1),1);reshape(U,entradas*N,1)];%trasnforma a matriz em uma unico vetor
P = [X0;X_r];
nlp_prob = struct('f',J,'x',opt_variables,'g',g,'p',P);
opts = struct;
opts.ipopt.max_iter = 1000;
opts.ipopt.print_level = 0;
opts.print_time = 0;
opts.ipopt.acceptable_tol = 10^-4;
opts.ipopt.acceptable_obj_change_tol = 10^-3;
solver = nlpsol('solver','ipopt',nlp_prob,opts);


args  =struct;
%maximo e minimo das entradas de controle

args.lbg(1:estados*(N+1)) = 0; % -1e-20 % Equality constraints
args.ubg(1:estados*(N+1)) = 0; % 1e-20 % Equality constraints



args.lbx(1:estados:estados*(N+1),1) = xmin;% lower bound of the states x 
args.lbx(2:estados:estados*(N+1),1) = ymin;% lower bound of the states  y
args.lbx(3:estados:estados*(N+1),1) = 0;% lower bound of the states z

args.lbx(4:estados:estados*(N+1),1) = -20;% lower bound of the states u 
args.lbx(5:estados:estados*(N+1),1) = -20;% lower bound of the states  v
args.lbx(6:estados:estados*(N+1),1) = -20;% lower bound of the states w


args.lbx(7:estados:estados*(N+1),1) = -6;% lower bound of the states p 
args.lbx(8:estados:estados*(N+1),1) = -6;% lower bound of the states  q
args.lbx(9:estados:estados*(N+1),1) = -6;% lower bound of the states r


args.lbx(10:estados:estados*(N+1),1) = -pi/2;% lower bound of the states w_alpha2 
args.lbx(11:estados:estados*(N+1),1) = -pi/2;% lower bound of the states  w_alpha3
args.lbx(12:estados:estados*(N+1),1) = -pi/2;% lower bound of the states w_alpah4
args.lbx(13:estados:estados*(N+1),1) = -pi/2;% lower bound of the states w_alpha5 



args.lbx(14:estados:estados*(N+1),1) = -1;% lower bound of the states rb11 
args.lbx(15:estados:estados*(N+1),1) = -1;% lower bound of the states  rb12
args.lbx(16:estados:estados*(N+1),1) = -1;% lower bound of the states rb33

args.lbx(17:estados:estados*(N+1),1) = -1;% lower bound of the states  rb22
args.lbx(18:estados:estados*(N+1),1) = -1;% lower bound of the states  rb22
args.lbx(19:estados:estados*(N+1),1) = -1;% lower bound of the states rb23

args.lbx(20:estados:estados*(N+1),1) = -1;% lower bound of the states rb31 
args.lbx(21:estados:estados*(N+1),1) = -1;% lower bound of the states  rb32
args.lbx(22:estados:estados*(N+1),1) = -1;% lower bound of the states rb33

args.lbx(23:estados:estados*(N+1),1) = -1;% lower bound of the states  ra2_12
args.lbx(24:estados:estados*(N+1),1) = -1;% lower bound of the states ra2_13

args.lbx(25:estados:estados*(N+1),1) = -1;% lower bound of the states  ra3_12
args.lbx(26:estados:estados*(N+1),1) = -1;% lower bound of the states ra3_13

args.lbx(27:estados:estados*(N+1),1) = -1;% lower bound of the states  ra4_12
args.lbx(28:estados:estados*(N+1),1) = -1;% lower bound of the states ra4_13

args.lbx(29:estados:estados*(N+1),1) = -1;% lower bound of the states  ra5_12
args.lbx(30:estados:estados*(N+1),1) = -1;% lower bound of the states ra5_13

%entradas
args.lbx(estados*(N+1)+1:entradas:estados*(N+1)+entradas*N,1) = 0;
args.lbx(estados*(N+1)+2:entradas:estados*(N+1)+entradas*N,1) = 0;
args.lbx(estados*(N+1)+3:entradas:estados*(N+1)+entradas*N,1) = 0;
args.lbx(estados*(N+1)+4:entradas:estados*(N+1)+entradas*N,1) = 0;
args.lbx(estados*(N+1)+5:entradas:estados*(N+1)+entradas*N,1) = -2;
args.lbx(estados*(N+1)+6:entradas:estados*(N+1)+entradas*N,1) = -2;
args.lbx(estados*(N+1)+7:entradas:estados*(N+1)+entradas*N,1) = -2;
args.lbx(estados*(N+1)+8:entradas:estados*(N+1)+entradas*N,1) = -2;

% 
% args.lbx(estados*(N+1)+entradas*N+1:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+2:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+3:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+4:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+5:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+6:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+7:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+8:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+9:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;
% args.lbx(estados*(N+1)+entradas*N+10:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = -inf;


args.ubx(1:estados:estados*(N+1),1) = xmax;% upper bound of the states x 
args.ubx(2:estados:estados*(N+1),1) = ymax;% upper bound of the states  y
args.ubx(3:estados:estados*(N+1),1) = 30;% upper bound of the states z

args.ubx(4:estados:estados*(N+1),1) = 20;% upper bound of the states u 
args.ubx(5:estados:estados*(N+1),1) = 20;% upper bound of the states  v
args.ubx(6:estados:estados*(N+1),1) = 20;% upper bound of the states w


args.ubx(7:estados:estados*(N+1),1) = 6;% upper bound of the states p 
args.ubx(8:estados:estados*(N+1),1) = 6;% upper bound of the states  q
args.ubx(9:estados:estados*(N+1),1) = 6;% upper bound of the states r


args.ubx(10:estados:estados*(N+1),1) = pi/2;% upper bound of the states w_alpha2 
args.ubx(11:estados:estados*(N+1),1) = pi/2;% upper bound of the states  w_alpha3
args.ubx(12:estados:estados*(N+1),1) = pi/2;% upper bound of the states w_alpah4
args.ubx(13:estados:estados*(N+1),1) = pi/2;% upper bound of the states w_alpha5 



args.ubx(14:estados:estados*(N+1),1) = 1;% upper bound of the states rb11 
args.ubx(15:estados:estados*(N+1),1) = 1;% upper bound of the states  rb12
args.ubx(16:estados:estados*(N+1),1) = 1;% upper bound of the states rb33

args.ubx(17:estados:estados*(N+1),1) = 1;% upper bound of the states  rb22
args.ubx(18:estados:estados*(N+1),1) = 1;% upper bound of the states  rb22
args.ubx(19:estados:estados*(N+1),1) = 1;% upper bound of the states rb23

args.ubx(20:estados:estados*(N+1),1) = 1;% upper bound of the states rb31 
args.ubx(21:estados:estados*(N+1),1) = 1;% upper bound of the states  rb32
args.ubx(22:estados:estados*(N+1),1) = 1;% upper bound of the states rb33

args.ubx(23:estados:estados*(N+1),1) = 1;% upper bound of the states  ra2_12
args.ubx(24:estados:estados*(N+1),1) = 1;% upper bound of the states ra2_13
args.ubx(25:estados:estados*(N+1),1) = 1;% upper bound of the states  ra3_12
args.ubx(26:estados:estados*(N+1),1) = 1;% upper bound of the states ra3_13

args.ubx(27:estados:estados*(N+1),1) = 1;% upper bound of the states  ra4_12
args.ubx(28:estados:estados*(N+1),1) = 1;% upper bound of the states ra4_13

args.ubx(29:estados:estados*(N+1),1) = 1;% upper bound of the states  ra5_12
args.ubx(30:estados:estados*(N+1),1) = 1;% upper bound of the states ra5_13

%entradas
args.ubx(estados*(N+1)+1:entradas:estados*(N+1)+entradas*N,1) = 80;
args.ubx(estados*(N+1)+2:entradas:estados*(N+1)+entradas*N,1) = 80;
args.ubx(estados*(N+1)+3:entradas:estados*(N+1)+entradas*N,1) = 80;
args.ubx(estados*(N+1)+4:entradas:estados*(N+1)+entradas*N,1) = 80;
args.ubx(estados*(N+1)+5:entradas:estados*(N+1)+entradas*N,1) = 2;
args.ubx(estados*(N+1)+6:entradas:estados*(N+1)+entradas*N,1) = 2;
args.ubx(estados*(N+1)+7:entradas:estados*(N+1)+entradas*N,1) = 2;
args.ubx(estados*(N+1)+8:entradas:estados*(N+1)+entradas*N,1) = 2;

% args.ubx(estados*(N+1)+entradas*N+1:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+2:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+3:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+4:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+5:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+6:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+7:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+8:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+9:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;
% args.ubx(estados*(N+1)+entradas*N+10:estados_ua:estados*(N+1)+entradas*N +estados_ua*N,1) = inf;






u_0(1) = 80;  % f2
u_0(2) = 80;  % f3
u_0(3) = 80;  % f4
u_0(4) = 80;  % f5
u_0(5) = 0;  % tau2
u_0(6) = 0;  % tau3
u_0(7) = 0;  % tau4
u_0(8) = 0;  % tau5
u_0 = Equilibrio(x_r)
u_0 = repmat(u_0,1,N);

t_max = 40;
tolerancia = 0.1;

u_otimo = [];
x_otimo = [];
d0 = 4;
custo =[];
i = 0
u_a0 =zeros(estados_ua,N);
 cont = 0;
 cont2 = 0;
%[a_E,b_E,c_E,E,pos_obs] = parametros_obs();
%ellipsoides = gerar_16_elipsoides();
while(norm((x0(1:3)-x_r(1:3))'*(x0(1:3)-x_r(1:3)))>tolerancia)
  
x_0 = repmat(x0, 1, N+1);
args.p = [x0; x_r];
args.x0 = [reshape(x_0, estados*(N+1), 1); reshape(u_0, entradas*N, 1)];
sol = solver('x0', args.x0, 'lbx', args.lbx, 'ubx', args.ubx, 'lbg', args.lbg, 'ubg', args.ubg, 'p', args.p);
custo = [custo, full(sol.f)];
memoria = full(sol.x);
u_0 = reshape(memoria(estados*(N+1)+1:estados*(N+1)+entradas*N),entradas,N); %transforma o vetor linha para o formato matricial de novo
% u_a0 = reshape(memoria(estados*(N+1)+entradas*N+1:estados*(N+1)+entradas*N+estados_ua*N),estados_ua,N); %transforma o vetor linha para o formato matricial de novo_a
% VerificaÃ§Ã£o do status da soluÃ§Ã£o
disp('d0:')
d0 = memoria(end)
if solver.stats.success
  

else
    disp('O solver nÃ£o conseguiu otimizar.');
    
end

u_otimo = [u_otimo,u_0(:,1)]; 
x_next = IntegrationEuler(x_0(:,1),u_0(:,1),amost);
x_otimo = [x_otimo,x_next];




u_0 = [u_0(:,2:end),u_0(:,end)];
x0 = x_next;
if(cont == 1)
   xi =[x_otimo(1,end);x_otimo(2,end);x_otimo(3,end)];
    R_BI = [x_otimo(14,end),x_otimo(15,end),x_otimo(16,end);x_otimo(17,end),x_otimo(18,end),x_otimo(19,end);x_otimo(20,end),x_otimo(21,end),x_otimo(22,end)];
    Q_b = create_ellipsoid_matrix(R_BI, rx, ry, h);
 delta_val = delta_function(xi, Q_b, A, b)
    disp('Estados:')
    x0

% Plotar o trajeto
hold on
% Supondo que você já tem:
% x_otimo(1,end), x_otimo(2,end), x_otimo(3,end)  -> ponto final da trajetória
plot3(x_otimo(1,end), x_otimo(2,end), x_otimo(3,end),'*r');


% Plota as faces deslocadas pelo centro p
patch(p(1)+[x(1) x(2) x(2) x(1)], p(2)+[y(1) y(1) y(1) y(1)], p(3)+[z(1) z(1) z(2) z(2)], 'r','FaceAlpha',0.3); % frente
patch(p(1)+[x(1) x(2) x(2) x(1)], p(2)+[y(2) y(2) y(2) y(2)], p(3)+[z(1) z(1) z(2) z(2)], 'g','FaceAlpha',0.3); % trás
patch(p(1)+[x(1) x(1) x(1) x(1)], p(2)+[y(1) y(2) y(2) y(1)], p(3)+[z(1) z(1) z(2) z(2)], 'b','FaceAlpha',0.3); % lado esquerdo
patch(p(1)+[x(2) x(2) x(2) x(2)], p(2)+[y(1) y(2) y(2) y(1)], p(3)+[z(1) z(1) z(2) z(2)], 'y','FaceAlpha',0.3); % lado direito
patch(p(1)+[x(1) x(2) x(2) x(1)], p(2)+[y(1) y(2) y(2) y(1)], p(3)+[z(1) z(1) z(1) z(1)], 'c','FaceAlpha',0.3); % chão
patch(p(1)+[x(1) x(2) x(2) x(1)], p(2)+[y(1) y(2) y(2) y(1)], p(3)+[z(2) z(2) z(2) z(2)], 'm','FaceAlpha',0.3); % teto

patch(p1(1)+[x1(1) x1(2) x1(2) x1(1)], p1(2)+[y1(1) y1(1) y1(1) y1(1)], p1(3)+[z1(1) z1(1) z1(2) z1(2)], 'r','FaceAlpha',0.3); % frente
patch(p1(1)+[x1(1) x1(2) x1(2) x1(1)], p1(2)+[y1(2) y1(2) y1(2) y1(2)], p1(3)+[z1(1) z1(1) z1(2) z1(2)], 'g','FaceAlpha',0.3); % trás
patch(p1(1)+[x1(1) x1(1) x1(1) x1(1)], p1(2)+[y1(1) y1(2) y1(2) y1(1)], p1(3)+[z1(1) z1(1) z1(2) z1(2)], 'b','FaceAlpha',0.3); % lado esquerdo
patch(p1(1)+[x1(2) x1(2) x1(2) x1(2)], p1(2)+[y1(1) y1(2) y1(2) y1(1)], p1(3)+[z1(1) z1(1) z1(2) z1(2)], 'y','FaceAlpha',0.3); % lado direito
patch(p1(1)+[x1(1) x1(2) x1(2) x1(1)], p1(2)+[y1(1) y1(2) y1(2) y1(1)], p1(3)+[z1(1) z1(1) z1(1) z1(1)], 'c','FaceAlpha',0.3); % chão
patch(p1(1)+[x1(1) x1(2) x1(2) x1(1)], p1(2)+[y1(1) y1(2) y1(2) y1(1)], p1(3)+[z1(2) z1(2) z1(2) z1(2)], 'm','FaceAlpha',0.3); % teto

   cont = 0;
end
cont = cont+1;
%  Rb = [x0(14),x0(15),x0(16);x0(17),x0(18),x0(19);x0(20),x0(21),x0(22)]; 
%  cb = [x0(1);x0(2);x0(3)];
%   ab = [1.5,1,0.25];
% 
% % if(cont2 ==5)
 %plotar_elipsoides(ellipsoides, ab, cb, Rb)
% %  for l = 1:3
% %  dist_aprox = ellipsoid_distance(ellipsoides{l}.a,ab,cb,ellipsoides{l}.C,Rb,ellipsoides{l}.R)
% %  end
% % cont2 = 0;
% % end
% % cont2 = cont2+1;

end
