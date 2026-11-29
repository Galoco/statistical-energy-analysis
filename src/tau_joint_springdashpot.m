function tau = tau_joint_springdashpot(wc, Z1, Z2, Kp, C)
% Frequency-dependent power transmission coefficient across a spring-damper joint
% wc: Nb x 1 rad/s
% Z1,Z2: scalars [N*s/m]
% Kp: [N/m], C: [N*s/m]

    Kc = Kp + 1i*wc*C;           % complex stiffness
    alpha = Kc ./ (1i*wc);       % impedance-like term: K/(iω)

    vr = (Z1.*(Z2+alpha) - Z2.*alpha) ./ (Z1.*(Z2+alpha) + Z2.*alpha);
    vt = alpha .* (1 + vr) ./ (Z2 + alpha);

    tau = (Z2/Z1) * abs(vt).^2;
    tau = max(0, min(real(tau), 1));   % safety
end