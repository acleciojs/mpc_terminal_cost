function [v_IN] = v_I_N(R_IB,d_B_N,V_IB,W_IB)
v_IN = R_IB*S(W_IB)*d_B_N+V_IB;
end

