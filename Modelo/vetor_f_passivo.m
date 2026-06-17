function [vetor_f_air] = vetor_f_passivo(xp,R)
[p,sigma,c_dc,c_da,c_dr,d_BF,d_CRB,d_CLB,d_WRB,d_WLB,d_A4VL,d_A5VR,S_F,S_C,S_W,S_V] = parametros_aerodinamicos();
[d_BC1,dAB,dCA,m,beta,I] = parametros();
W_IB = [xp(4);xp(5);xp(6)];
V_IB = [xp(1);xp(2);xp(3)];
delta = [0;0;0];

%matrizes de rota��o
R_IB = R{1};
R_C4 = R{4};
R_C5 = R{5};
R_IWL = R_IB*Rotacao(sigma,'x');
R_IWR = R_IB*Rotacao(-sigma,'x');
R_IVL = R_IB*R_C4*Rotacao(-pi/2,'y');
R_IVR = R_IB*R_C5*Rotacao(-pi/2,'y');


%Acelera��es dos tilts]
W_C4C4 = xp(9)*a_i(4,beta);
W_C5C5 = xp(10)*a_i(5,beta);
%poscioes VL VR
p_BV4 = p_B_Vi(d_A4VL,dAB{3},R_C4);
p_BV5 = p_B_Vi(d_A5VR,dAB{4},R_C5);
%velocidade do;s centros aerodinamicos
v_IF  = v_I_N(R_IB,d_BF,V_IB,W_IB);
v_ICR = v_I_N(R_IB,d_CRB,V_IB,W_IB);
v_ICL = v_I_N(R_IB,d_CLB,V_IB,W_IB);
v_IWR = v_I_N(R_IB,d_WRB,V_IB,W_IB);
v_IWL = v_I_N(R_IB,d_WLB,V_IB,W_IB);
v_IVL = v_I_Vi(p_BV4,V_IB,W_IB,W_C4C4,R_C4,R_IB);
v_IVR = v_I_Vi(p_BV5,V_IB,W_IB,W_C5C5,R_C5,R_IB);

% Componentes relative wind
x1 = R_IB'*(v_IF-delta);
u_F = x1(1);
v_F = x1(2);
w_F = x1(3);
x2 = R_IB'*(v_ICR-delta);
u_CR = x2(1);
v_CR = x2(2);
w_CR = x2(3);
x3 = R_IB'*(v_ICL-delta);
u_CL = x3(1);
v_CL = x3(2);
w_CL = x3(3);
x4 = R_IWR'*(v_IWR-delta);
u_WR = x4(1);
v_WR = x4(2);
w_WR = x4(3);
x5 = R_IWL'*(v_IWL-delta);
u_WL = x5(1);
v_WL = x5(2);
w_WL = x5(3);
x6 = R_IVR'*(v_IVR-delta);
u_VR = x6(1);
v_VR = x6(2);
w_VR = x6(3);
x7 = R_IVL'*(v_IVL-delta);
u_VL = x7(1);
v_VL = x7(2);
w_VL = x7(3);
% The magnitude of the relative wind
v_Fxz = sqrt(w_F^2+u_F^2);
v_Fxy = sqrt(v_F^2+u_F^2);

v_CRxz = sqrt(w_CR^2+u_CR^2);
v_CRxy = sqrt(v_CR^2+u_CR^2);

v_CLxz = sqrt(w_CL^2+u_CL^2);
v_CLxy = sqrt(v_CL^2+u_CL^2);

v_WRxz = sqrt(w_WR^2+u_WR^2);
v_WRxy = sqrt(v_WR^2+u_WR^2);

v_WLxz = sqrt(w_WL^2+u_WL^2);
v_WLxy = sqrt(v_WL^2+u_WL^2);

v_VRxz = sqrt(w_VR^2+u_VR^2);
v_VRxy = sqrt(v_VR^2+u_VR^2);

v_VLxz = sqrt(w_VL^2+u_VL^2);
v_VLxy = sqrt(v_VL^2+u_VL^2);
%Orientation of the relative wind
alpha_Fxz = atan2(w_F,u_F);
beta_Fxy = atan2(v_F,u_F);

alpha_CRxz = atan2(w_CR,u_CR);
beta_CRxy = atan2(v_CR,u_CR);

alpha_CLxz = atan2(w_CL,u_CL);
beta_CLxy = atan2(v_CL,u_CL);

alpha_WRxz = atan2(w_WR,u_WR);
beta_WRxy = atan2(v_WR,u_WR);

alpha_WLxz = atan2(w_WL,u_WL);
beta_WLxy = atan2(v_WL,u_WL);

alpha_VRxz = atan2(w_VR,u_VR);
beta_VRxy = atan2(v_VR,u_VR);

alpha_VLxz = atan2(w_VL,u_VL);
beta_VLxy = atan2(v_VL,u_VL);
%The aerodynamic pressure
k_Fxz = 0.5*p*v_Fxz^2;
k_Fxy = 0.5*p*v_Fxy^2;

k_CLxz = 0.5*p*v_CLxz^2;
k_CLxy = 0.5*p*v_CLxy^2;

k_CRxz = 0.5*p*v_CRxz^2;
k_CRxy = 0.5*p*v_CRxy^2;

k_WLxz = 0.5*p*v_WLxz^2;
k_WLxy = 0.5*p*v_WLxy^2;

k_WRxz = 0.5*p*v_WRxz^2;
k_WRxy = 0.5*p*v_WRxy^2;

k_VLxz = 0.5*p*v_VLxz^2;
k_VLxy = 0.5*p*v_VLxy^2;

k_VRxz = 0.5*p*v_VRxz^2;
k_VRxy = 0.5*p*v_VRxy^2;
%vetores unitarios
ax = [1;0;0];
ay = [0;1;0];
az = [0;0;1];
% Matrizes de rota��o
R_alphaF  = Rotacao(-alpha_Fxz,'y');
R_betaF   = Rotacao(-beta_Fxy,'z'); 
R_alphaCR = Rotacao(-alpha_CRxz,'y'); 
R_alphaCL = Rotacao(-alpha_CLxz,'y'); 
R_alphaWR = Rotacao(-alpha_WRxz,'y'); 
R_alphaWL = Rotacao(-alpha_WLxz,'y');
R_x_sigma = Rotacao(sigma,'x');
R_x_sigma_inv = Rotacao(-sigma,'x');
%coeficintes aerodinamicos
[c_dFxz,c_lFxz,c_dFxy,c_yFxy, c_dW_alpha_WR, c_lW_alpha_WR, c_dW_alpha_WL, c_lW_alpha_WL, c_dC_alpha_CR, c_lC_alpha_CR, c_dC_alpha_CL, c_lC_alpha_CL, c_Vd_beta_VR, c_Vy_beta_VR, c_Vd_beta_VL, c_Vy_beta_VL]  = Coeficientes_aerodinamicos(alpha_Fxz,beta_Fxy,alpha_WRxz,alpha_WLxz,alpha_CRxz,alpha_CLxz,beta_VRxy,beta_VLxy);

F_air1 = -R_IB*R_alphaF*k_Fxz*S_F*(c_dFxz*ax-c_lFxz*az);
F_air2 = -R_IB*R_betaF*k_Fxy*S_F*(c_dFxy*ax-c_yFxy*ay);
F_air3 = -R_IB*R_alphaCR*k_CRxz*S_C*(c_dC_alpha_CR*ax-c_lC_alpha_CR*az);
F_air4 = -R_IB*R_alphaCL*k_CLxz*S_C*(c_dC_alpha_CL*ax-c_lC_alpha_CL*az);
F_air5 = -R_IB*R_x_sigma_inv*R_alphaWR*k_WRxz*S_W*(c_dW_alpha_WR*ax-c_lW_alpha_WR*az);
F_air6 = -R_IB*R_x_sigma*R_alphaWL*k_WLxz*S_W*(c_dW_alpha_WL*ax-c_lW_alpha_WL*az);
F_air7 = -R_IB*R_C5*Rotacao(-pi/2,'y')*k_VRxz*S_V*(c_Vd_beta_VR*ax-c_Vy_beta_VR*ay);
F_air8 = -R_IB*R_C4*Rotacao(-pi/2,'y')*k_VLxy*S_V*(c_Vd_beta_VL*ax-c_Vy_beta_VL*ay);
F_air = F_air1+F_air2+F_air3+F_air4+F_air5+F_air6+F_air7+F_air8;

tau_air1 = -S(R_IB'*F_air1+R_IB'*F_air2)*d_BF;
tau_air2 = -S(R_IB'*F_air3)*d_CRB;
tau_air3 = -S(R_IB'*F_air4)*d_CLB;
tau_air4 = -S(R_IB'*F_air5)*d_WRB;
tau_air5 = -S(R_IB'*F_air6)*d_WLB;
tau_air6 = -S(R_IB'*F_air7)*p_BV5;
tau_air7 = -S(R_IB'*F_air8)*p_BV4;

tau_air = tau_air1+tau_air2+tau_air3+tau_air4+tau_air5+tau_air6+tau_air7;
tau_air_VR = -a_i(5,beta)'*S((R_IB*R_C5)'*F_air7)*d_A5VR;
tau_air_VL = -a_i(4,beta)'*S((R_IB*R_C4)'*F_air8)*d_A4VL;

vetor_f_air = [F_air;tau_air;0;0;tau_air_VL;tau_air_VR];


end

