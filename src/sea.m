clear all; clc; close all;

%% general parameters for the model
%freqs grid
fminMF=1000;

fmin = 100;
fmax = 20000;

r = 2^(1/3);

kmin = ceil( log(fmin/fminMF) / log(r) );
kmax = floor( log(fmax/fminMF) / log(r) );

k = (kmin:kmax).';
fc = fminMF * r.^k;     % third-octave band center frequencies

wc = 2*pi*fc;
wc = wc(:); % 22X1
fc = fc(:);

Nb= numel(wc);
Nsubsyt=3;
% eta = zeros(subsyt, subsyt);

%force applied to the system
F0=1;%1 N

%% Longitudinal characteristics
L = [8; 12; 8]; %m
A = [0.1; 0.2; 0.1]; % cross-sectional areasm^2

%aluminium
E = 70e9;
rho = 2700;
cg = sqrt(E/rho);
n_long = L/(pi*cg); %3x1 [modes/(rad/s)]

%% Simulation longitudinal
n = n_long;

%Assuming that the loss factor is going to be equal to all freqs and
%assuming that I now I want to have mo = 0.3 at 1khz
mo = 0.3;
eta_c = mo ./ (fminMF*2*pi * n); %3x1 internal loss factors for each system
eta_c = eta_c(:);

%% Calculation of Transmission coef longitudinal
% frequency independent
Zc = rho * cg .* A(:);                 % 3x1 [N*s/m]
Zc = Zc(:);

Yre0 = (1 ./ Zc);         % for longitudinal cases
Pinj_long = 0.5 * F0^2 * Yre0;              % 3 x 1

% semi-infinite assumption
tau12 = 4*Zc(1)*Zc(2) / (Zc(1)+Zc(2))^2;
tau23 = 4*Zc(2)*Zc(3) / (Zc(2)+Zc(3))^2;

% Expansion to vectors to have accordance in dimensions(Nb x 1)
tau12 = tau12 * ones(Nb,1);
tau23 = tau23 * ones(Nb,1);

%% New model for 3 subsystems (longitudinal)

%tau = 0.05;
Esol = zeros(Nsubsyt, Nb);
Pinj = [Pinj_long(1); 0; 0]; %1N in subsystem 1 as default input force
%Solving SEA GENERAL for each band
for k = 1:Nb
    w = wc(k);

    % tau can be scalar (long) or vector (bending); %convertion of tau to factor K
    % eta_12 = (2/(w*n1)) * (1 - tau)/tau   (wave approach, normal incidence, semi-infinite)
    eps_tau = 1e-12; % avoid divide by 0
    tau12k = max(tau12(k), eps_tau);
    tau23k = max(tau23(k), eps_tau);

    eta12 = (2/(w*n(1))) * (1 - tau12k)/tau12k;
    eta21 = (2/(w*n(2))) * (1 - tau12k)/tau12k;

    eta23 = (2/(w*n(2))) * (1 - tau23k)/tau23k;
    eta32 = (2/(w*n(3))) * (1 - tau23k)/tau23k;

    etacpl = zeros(Nsubsyt);
    etacpl(1,2) = eta12;
    etacpl(2,1) = eta21;
    etacpl(2,3) = eta23;
    etacpl(3,2) = eta32;

    Asea = -etacpl.';                               % puts -eta_ji in (i,j)
    Asea(1:Nsubsyt+1:end) = eta_c + sum(etacpl,2);  % diagonal

    % A*E*w = Pinj
    Esol(:,k) = Asea \ (Pinj / w);
end
%% Plot (energies/n ratio vs frequency) Longitudinal
% -------------------------
n=n(:);
E_n_ratio = Esol ./ n;

figure;
lineStyles = {'-','--',':'}; 
semilogx(fc, 10*log10(E_n_ratio), 'LineWidth', 1.5);
grid on;
title('Normalized energy E_i/n_i (per modal density), shown in dB relative scale. Longitudinal waves')
xlabel('f_c [Hz]');
% This should be in J*Hz in a db scale, as there is no reference for Energy
% divided by modal density in this plot, it's prefer to use it for non dimensional analysis
% only
ylabel('10 log_{10}(E_i/n_i) [dB, arbitrary ref]');
legend('E_1/n_1','E_2/n_2','E_3/n_3','Location','best');
%% PARAM: Pinj cases LONG
Pinj_list = [Pinj_long(1) 0 0;
    0 Pinj_long(2) 0;
    0 0 Pinj_long(3)];

case_labels = {'Inject in 1','Inject in 2','Inject in 3'};
Nc = Nsubsyt;%number of subsystems

Esol_all    = zeros(Nsubsyt, Nb, Nc);
E_n_ratio  = zeros(Nsubsyt, Nb, Nc);

%to make it sure
n = n(:);
eta_c = eta_c(:);

for cidx = 1:Nc

    Pinj = Pinj_list(:,cidx);
    for k = 1:Nb
        w = wc(k);

        %update coupling each band
        eps_tau = 1e-12; % avoid divide by 0
        tau12k = max(tau12(k), eps_tau);
        tau23k = max(tau23(k), eps_tau);

        eta12 = (2/(w*n(1))) * (1 - tau12k)/tau12k;
        eta21 = (2/(w*n(2))) * (1 - tau12k)/tau12k;

        eta23 = (2/(w*n(2))) * (1 - tau23k)/tau23k;
        eta32 = (2/(w*n(3))) * (1 - tau23k)/tau23k;

        etacpl = zeros(Nsubsyt);
        etacpl(1,2) = eta12;
        etacpl(2,1) = eta21;
        etacpl(2,3) = eta23;
        etacpl(3,2) = eta32;

        Asea = -etacpl.';
        Asea(1:Nsubsyt+1:end) = eta_c + sum(etacpl,2);

        Esol_all(:,k,cidx) = Asea \ (Pinj / w);
        % CHECKS
        recip_12 = n(1)*eta12 - n(2)*eta21;
        recip_23 = n(2)*eta23 - n(3)*eta32;
        if abs(recip_12) > 1e-8 || abs(recip_23) > 1e-8
            warning('Reciprocity violated at k=%d', k);
        end
    end

    E_n_ratio(:,:,cidx) = Esol_all(:,:,cidx) ./ n;
end

% Plot


for cidx = 1:Nc
    figure; hold on; grid on;

    X = squeeze(E_n_ratio(:,:,cidx)); % Nsub x Nb
    X(X<=0) = NaN;                     % avoid log of nonpositive

    for i = 1:Nsubsyt
        semilogx(fc, 10*log10(X(i,:)), ...
            'LineWidth', 1.5, ...
            'LineStyle', lineStyles{i}, ...
            'MarkerIndices', round(linspace(1, numel(fc), 10)), ...
            'DisplayName', sprintf('E%d/n%d', i, i));
    end
    set(gca,'XScale','log');
    xlabel('f_c [Hz]');
    ylabel('10 log_{10}(E_i/n_i) [dB, arbitrary ref]');
    title('Normalized energy E_i/n_i (per modal density), shown in dB relative scale for Power', case_labels{cidx});
    legend('Location','best');
end

%% Param:  eta_c LONG
eta_c0 = eta_c(:);
g_list = logspace(-1, 1, 5);
Ng = numel(g_list);
Pinj = [Pinj_long(1); 0; 0];

% Storage
E_n_ratio_eta = zeros(Nsubsyt, Nb, Ng);            % (i, k, m)

for midx = 1:Ng
    eta_c = (g_list(midx) * eta_c0);

    for k = 1:Nb
        w = wc(k);

        %update coupling each band
        eps_tau = 1e-12; % avoid divide by 0
        tau12k = max(tau12(k), eps_tau);
        tau23k = max(tau23(k), eps_tau);

        eta12 = (2/(w*n(1))) * (1 - tau12k)/tau12k;
        eta21 = (2/(w*n(2))) * (1 - tau12k)/tau12k;

        eta23 = (2/(w*n(2))) * (1 - tau23k)/tau23k;
        eta32 = (2/(w*n(3))) * (1 - tau23k)/tau23k;

        etacpl = zeros(Nsubsyt);
        etacpl(1,2) = eta12;
        etacpl(2,1) = eta21;
        etacpl(2,3) = eta23;
        etacpl(3,2) = eta32;

        Asea = -etacpl.';
        Asea(1:Nsubsyt+1:end) = eta_c + sum(etacpl,2);

        E = Asea \ (Pinj / w);                  % 3x1
        E_n_ratio_eta(:,k,midx) = E ./ n;          % 3x1
        % CHECKS
        recip_12 = n(1)*eta12 - n(2)*eta21;
        recip_23 = n(2)*eta23 - n(3)*eta32;
        if abs(recip_12) > 1e-8 || abs(recip_23) > 1e-8
            warning('Reciprocity violated at k=%d', k);
        end
    end
end

%% Bending characteristics
Lx = [1.2; 1.5; 1.2];   % [m]
Ly = [0.8; 1.0; 0.8];   % [m]
h  = [3e-3; 5e-3; 3e-3];% [m]  thickness

% aluminium
E  = 70e9;              % [Pa]
rho = 2700;             % [kg/m^3]  (your 7200 is not aluminium)
nu = 0.33;              %

S = Lx .* Ly;                           %  [m^2]
D = E .* h.^3 ./ (12*(1-nu^2));         %  [N*m]
m = rho .* h;                            % mass per unit area [kg/m^2]

% SEA high-frequency approx
n_bending = (S./(4*pi)) .* sqrt(m./D);  % [modes/(rad/s)]  3x1

% cg_bending(i,k) = 2*(D/m)^(1/4)*sqrt(wc)
cg_bending = zeros(3,Nb);

for i=1:3
    cg_bending(i,:) = 2*(D(i)/m(i))^(1/4) * sqrt(wc(:)).'; % 1xNb
end
%% simulation bending
n = n_bending;

%Assuming that the loss factor is going to be equal to all freqs and
%assuming that I now I want to have mo = 0.3 at 1khz
mo = 0.3;
eta_c = mo ./ (fminMF*2*pi * n); %3x1 internal loss factors for each system
eta_c = eta_c(:);
eta_ref = 0.05; % %5 loss(just for simulation C
% Junction parameters % C12 is taken
K12p = 1e10;   C12 = eta_ref*K12p/(2*pi*fminMF);
K23p = 1e10;   C23 = eta_ref*K23p/(2*pi*fminMF);

%% Transmission coef bending waves
%Re{Y} ~ (1/(8*sqrt(D*m)))
% so Zb_i ~ 1/  Re{Y} with D [N*m], m [kg/m^2] -> sqrt(D*m) [N*s/m]
% cg_bending is 3 x Nb

m = m(:); S = S(:);%to be sure
if any(m<=0) || any(S<=0)
    error('For bending: m and S must be positive.');
end

Yre0 = 1 ./ (8 * sqrt(D(:).*m(:)));       % 3x1
Pinj_w = 0.5 * F0^2 * Yre0;              % 3xNb

Zb = 1 ./ Yre0;     % 3x1
Zb = Zb(:);

tau12 = tau_joint_springdashpot(wc, Zb(1), Zb(2), K12p, C12);  % Nb x 1
tau23 = tau_joint_springdashpot(wc, Zb(2), Zb(3), K23p, C23);  % Nb x 1

tau12 = tau12(:);
tau23 = tau23(:);

Esol = zeros(Nsubsyt, Nb);
Pinj = [Pinj_w(1); 0; 0];
%Solving SEA GENERAL for each band
for k = 1:Nb
    w = wc(k);

    % tau can be scalar (long) or vector (bending); %convertion of tau to factor K
    % eta_12 = (2/(w*n1)) * (1 - tau)/tau   (wave approach, normal incidence, semi-infinite)
    eps_tau = 1e-12; % avoid divide by 0
    tau12k = max(tau12(k), eps_tau);
    tau23k = max(tau23(k), eps_tau);

    eta12 = (2/(w*n(1))) * (1 - tau12k)/tau12k;
    eta21 = (2/(w*n(2))) * (1 - tau12k)/tau12k;

    eta23 = (2/(w*n(2))) * (1 - tau23k)/tau23k;
    eta32 = (2/(w*n(3))) * (1 - tau23k)/tau23k;

    etacpl = zeros(Nsubsyt);
    etacpl(1,2) = eta12;
    etacpl(2,1) = eta21;
    etacpl(2,3) = eta23;
    etacpl(3,2) = eta32;

    Asea = -etacpl.';                               % puts -eta_ji in (i,j)
    Asea(1:Nsubsyt+1:end) = eta_c + sum(etacpl,2);  % diagonal

    % A*E*w = Pinj
    Esol(:,k) = Asea \ (Pinj / w);
    % CHECKS
    recip_12 = n(1)*eta12 - n(2)*eta21;
    recip_23 = n(2)*eta23 - n(3)*eta32;
    if abs(recip_12) > 1e-8 || abs(recip_23) > 1e-8
        warning('Reciprocity violated at k=%d', k);
    end
end

%% Plot (energies/n ratio vs frequency) BENDING
% -------------------------
n=n(:);
E_n_ratio = Esol ./ n;

figure;
semilogx(fc, 10*log10(E_n_ratio), 'LineWidth', 1.5);
grid on;
title('Normalized energy E_i/n_i (per modal density), shown in dB relative scale, Bending waves')
xlabel('f_c [Hz]');

ylabel('10 log_{10}(E_i/n_i) [dB, arbitrary ref]');
legend('E_1/n_1','E_2/n_2','E_3/n_3','Location','best');

%% PARAM: Pinj cases BENDING
Nc = Nsubsyt;%number of subsystems
Pinj_cases = zeros(3, Nb, Nc);

Pinj_cases(1,:,1) = Pinj_w(1);   % case 1: inject in subsystem 1
Pinj_cases(2,:,2) = Pinj_w(2);   % case 2: inject in subsystem 2
Pinj_cases(3,:,3) = Pinj_w(3);   % case 3: inject in subsystem 3

case_labels = {'Inject in 1','Inject in 2','Inject in 3'};

Esol_all    = zeros(Nsubsyt, Nb, Nc);
E_n_ratio  = zeros(Nsubsyt, Nb, Nc);

%to make it sure
n = n(:);
eta_c = eta_c(:);

for cidx = 1:Nc

    for k = 1:Nb
        w = wc(k);

        %update coupling each band
        eps_tau = 1e-12; % avoid divide by 0
        tau12k = max(tau12(k), eps_tau);
        tau23k = max(tau23(k), eps_tau);

        eta12 = (2/(w*n(1))) * (1 - tau12k)/tau12k;
        eta21 = (2/(w*n(2))) * (1 - tau12k)/tau12k;

        eta23 = (2/(w*n(2))) * (1 - tau23k)/tau23k;
        eta32 = (2/(w*n(3))) * (1 - tau23k)/tau23k;

        etacpl = zeros(Nsubsyt);
        etacpl(1,2) = eta12;
        etacpl(2,1) = eta21;
        etacpl(2,3) = eta23;
        etacpl(3,2) = eta32;

        Asea = -etacpl.';
        Asea(1:Nsubsyt+1:end) = eta_c + sum(etacpl,2);
        Pinj = Pinj_cases(:,k,cidx);     % 3x1
        Esol_all(:,k,cidx) = Asea \ (Pinj / w);
       
    end

    E_n_ratio(:,:,cidx) = Esol_all(:,:,cidx) ./ n;
end

% Plot
lineStyles = {'-','--',':'};     % subsystem 1/2/3

for cidx = 1:Nc
    figure; hold on; grid on;

    X = squeeze(E_n_ratio(:,:,cidx)); % Nsub x Nb
    X(X<=0) = NaN;                     % avoid log of nonpositive

    for i = 1:Nsubsyt
        semilogx(fc, 10*log10(X(i,:)), ...
            'LineWidth', 1.5, ...
            'LineStyle', lineStyles{i}, ...
            'MarkerIndices', round(linspace(1, numel(fc), 10)), ...
            'DisplayName', sprintf('E%d/n%d', i, i));
    end
    set(gca,'XScale','log');
    xlabel('f_c [Hz]');
    ylabel('10 log_{10}(E_i/n_i) [dB, arbitrary ref]');
    title('Normalized energy E_i/n_i (per modal density), shown in dB relative scale for Power ', case_labels{cidx});
    legend('Location','best');
end

%% Param:  eta_c  BENDING
eta_c0 = eta_c(:);
g_list = logspace(-1, 1, 5);
Ng = numel(g_list);

% Storage
E_n_ratio_eta = zeros(Nsubsyt, Nb, Ng);            % (i, k, m)
Pinj = [Pinj_w(1); 0; 0];
for midx = 1:Ng
    eta_c = (g_list(midx) * eta_c0);

    for k = 1:Nb
        w = wc(k);

        %update coupling each band
        eps_tau = 1e-12; % avoid divide by 0
        tau12k = max(tau12(k), eps_tau);
        tau23k = max(tau23(k), eps_tau);

        eta12 = (2/(w*n(1))) * (1 - tau12k)/tau12k;
        eta21 = (2/(w*n(2))) * (1 - tau12k)/tau12k;

        eta23 = (2/(w*n(2))) * (1 - tau23k)/tau23k;
        eta32 = (2/(w*n(3))) * (1 - tau23k)/tau23k;

        etacpl = zeros(Nsubsyt);
        etacpl(1,2) = eta12;
        etacpl(2,1) = eta21;
        etacpl(2,3) = eta23;
        etacpl(3,2) = eta32;

        Asea = -etacpl.';
        Asea(1:Nsubsyt+1:end) = eta_c + sum(etacpl,2);

        E = Asea \ (Pinj / w);                  % 3x1
        E_n_ratio_eta(:,k,midx) = E ./ n;          % 3x1
        
    end
end
