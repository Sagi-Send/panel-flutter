function f = rhs_func_aero(y, NModes_w, struct_mat_Minv, struct_mat_K, struct_mat_L2, ...
                           struct_mat_Aw, struct_mat_Awdot, F_load)
    % y = [q; qdot]
    q    = y(1:NModes_w);
    qdot = y(NModes_w+1 : 2*NModes_w);

    % cubic stiffness, L2(n,i,j,k) * q(i) * q(j) * q(k)
    Lq   = tensorprod(struct_mat_L2, q, 4, 1);
    Lqq  = tensorprod(Lq,  q, 3, 1);
    Lqqq = tensorprod(Lqq, q, 2, 1);

    f = [qdot; ...
         struct_mat_Minv * (F_load + Lqqq - (struct_mat_K + struct_mat_Aw) * q - struct_mat_Awdot * qdot)];
end
