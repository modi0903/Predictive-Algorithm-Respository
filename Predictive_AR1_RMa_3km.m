function [TT_mu_value,TT_sigma_value,PPR,transition_time_seconds] = CorrelatedShodowing4FUNn(HOM,HOM2,TTT,TTT2,v,tau_exec)

% --- Simulation Parameters ---
simulation_time = 500; %s
T = 150; %ms
dt = T/1000; % 0.150 seconds
Ns = fix(simulation_time/dt);
correlation_distance = 50; % m
d = dt*(v/3.6); % m

% --- Pathloss & Noise Parameters ---
Ld1 = 1.5; %km
Ld0 = 114.1; % dB (3GPP TR 38.901 RMa NLoS)
gammap = 3.86; % path loss exponent
Pt = 33; % dBm
SINR_threshold = -5; % dB
B_bw = 20e6; % Hz
F = 3; % dB
kTB = -174 + F + 10*log10(B_bw); 
Noise_lin = 10^(kTB/10);

% --- Geometry & Antenna Parameters ---
ISD = 3000; % meters
angles = (0:5) * (pi/3) - (pi/6);
gNB_x = ISD * cos(angles);
gNB_y = ISD * sin(angles);
h_BS = 35; % m
h_UE = 1.5; % m
downtilt_deg = 10; % deg
boresight_angles_deg = rad2deg(angles) + 180;

% --- Shadowing Parameters ---
rho_0 = 2^(-d/correlation_distance); 
sigma_0 = 6; 
A = rho_0; 
B_shad = sqrt(sigma_0*sigma_0*(1-A*A));

TTTn = ceil(TTT/T);
TTTn2 = ceil(TTT2/T);

iter = 5000; 
n_steps = round(tau_exec / dt);
beta = 1/20; 

% =========================================================================
% O(1) PRECOMPUTATION: Calculate Deterministic Geometry ONCE
% =========================================================================
Ns_total = Ns + n_steps; 
ue_x_traj = 1500 + (1:Ns_total)*d;

Prx_serve_det = zeros(1, Ns_total);
Prx_inf_det = zeros(6, Ns_total);

for i = 1:Ns_total
    d_serve = max(sqrt(ue_x_traj(i)^2)/1000, 0.035);
    boresight_serving = atan2d(0, ue_x_traj(i));
    G_s = compute3GPPGain(ue_x_traj(i), 0, h_UE, 0, 0, h_BS, boresight_serving, downtilt_deg);
    Prx_serve_det(i) = 10^((Pt + G_s - Ld0 - 10*gammap*log10(d_serve))/10);
    
    for k = 1:6
        d_inf = max(sqrt((ue_x_traj(i) - gNB_x(k))^2 + (0 - gNB_y(k))^2)/1000, 0.035);
        G_inf = compute3GPPGain(ue_x_traj(i), 0, h_UE, gNB_x(k), gNB_y(k), h_BS, boresight_angles_deg(k), downtilt_deg);
        Prx_inf_det(k, i) = 10^((Pt + G_inf - Ld0 - 10*gammap*log10(d_inf))/10);
    end
end

SINR_geom_det = 10*log10(Prx_serve_det ./ (sum(Prx_inf_det, 1) + Noise_lin));

% =========================================================================
% MEMORY PRE-ALLOCATION
% =========================================================================
max_events = iter * 50;  
transition_time_cumulative = zeros(1, max_events);
number_of_VHO   = zeros(1, iter);
ping_pong_VHO   = zeros(1, iter);
tt_idx = 0;

for iterate = 1:iter
    % 1. C-Compiled Fast Shadowing Generation
    noise_serve = randn(1, Ns);
    noise_inf   = randn(6, Ns);
    S0 = randn(1) * sigma_0;
    Shad_inf_0 = randn(6,1) * sigma_0;

    Shad = filter(B_shad, [1, -A], noise_serve, A * S0);
    Shad_inf = zeros(6, Ns);
    for k = 1:6
        Shad_inf(k,:) = filter(B_shad, [1, -A], noise_inf(k,:), A * Shad_inf_0(k));
    end
    
    % 2. Vectorized True SINR Calculation
    P_serve_lin = Prx_serve_det(1:Ns) .* (10.^(-Shad / 10));
    P_inf_lin_total = sum(Prx_inf_det(:, 1:Ns) .* (10.^(-Shad_inf / 10)), 1);
    
    SINR = 10*log10(P_serve_lin ./ (P_inf_lin_total + Noise_lin));
    
    % 3. Fast L3 Filter
    filteredSINR = zeros(1, Ns);
    SINR0 = -10;
    filteredSINR(1) = beta*SINR(1) + (1-beta)*SINR0;
    for i = 2:Ns
        filteredSINR(i) = beta*SINR(i) + (1-beta)*filteredSINR(i-1);
    end
    
    % 4. Vectorized Delta-Anchored Trend Forecast
    if n_steps == 0
        SINR_predicted = filteredSINR;
    else
        delta_geom = SINR_geom_det((1:Ns) + n_steps) - SINR_geom_det(1:Ns);
        
        window = 10;
        trend_per_step = zeros(1, Ns);
        trend_per_step(window+1:end) = (filteredSINR(window+1:end) - filteredSINR(1:end-window)) / window;
        
        % HORIZON-AWARE CLAMP: 
        % Cap max physical rate at 0.15, but ensure total trend shift never exceeds 3.0 dB
        max_trend = min(0.15, 3.0 / n_steps); 
        trend_per_step = max(min(trend_per_step, max_trend), -max_trend);
        
        SINR_predicted = filteredSINR + delta_geom + (trend_per_step * n_steps);
        SINR_predicted(1:window) = filteredSINR(1:window) + delta_geom(1:window);
    end
    
    % =========================================================================
    % O(E) EVENT-DRIVEN ASYMMETRIC DECISION LOGIC
    % =========================================================================
    HOM_fwd = HOM;
    HOM_bwd = HOM2;

    ind = crossing(SINR_predicted - (SINR_threshold + HOM_fwd));
    ind3 = crossing(filteredSINR - (SINR_threshold + HOM_fwd + HOM_bwd));
    
    l2 = length(ind);
    l3 = length(ind3);

    if isempty(ind) && isempty(ind3)
        events = [];
    else
        events = [ind', ones(l2, 1); ind3', 2*ones(l3, 1)];
        events = sortrows(events, 1)';
    end

    VHO=[]; VHO2=[];
    VHOindex1 = 1; VHOindex2 = 1;
    Nswitch = 1;

    for ei = 1:size(events, 2)
        j     = events(1, ei);
        etype = events(2, ei);
        
        if Nswitch == 1 && etype == 1
            jstar = find(ind == j, 1);
            if j < Ns && SINR_predicted(j) - SINR_predicted(j+1) > 0
                if jstar < l2
                    gap = ind(jstar+1) - j;
                else
                    gap = Ns - j;
                end
                if gap > TTTn
                    VHO(VHOindex1) = j;
                    VHOindex1 = VHOindex1 + 1;
                    Nswitch = 0;
                end
            end
            
        elseif Nswitch == 0 && etype == 2
            jstar = find(ind3 == j, 1);
            if j < Ns && filteredSINR(j) - filteredSINR(j+1) < 0
                if jstar < l3
                    gap = ind3(jstar+1) - j;
                else
                    gap = Ns - j;
                end
                if gap > TTTn2
                    VHO2(VHOindex2) = j;
                    VHOindex2 = VHOindex2 + 1;
                    Nswitch = 1;
                end
            end
        end
    end

    % Transition time logging
    ind2 = crossing(filteredSINR - SINR_threshold); 
    transition_time = zeros(1, length(VHO));
    for j = 1:length(VHO)
      idx_match = find(ind2 > VHO(j), 1);
      if ~isempty(idx_match)
        transition_time(j) = ind2(idx_match) - VHO(j);
      else
        transition_time(j) = Ns - VHO(j);
      end
    end
    
    number_of_VHO(iterate)  = length(VHO);
    ping_pong_VHO(iterate)  = length(VHO2);
    
    n_new = length(transition_time);
    if n_new > 0
        transition_time_cumulative(tt_idx+1 : tt_idx+n_new) = transition_time;
        tt_idx = tt_idx + n_new;
    end
end

transition_time_cumulative = transition_time_cumulative(1:tt_idx);

% Convert the raw accumulators from samples to physical seconds AND TRANSPOSE
transition_time_seconds = (transition_time_cumulative * T / 1000)';

if isempty(transition_time_seconds)
    error('No VHO events triggered. Predictive logic too strict.');
end

pd = fitdist(transition_time_seconds,'Normal');
PPR = sum(ping_pong_VHO)/sum(number_of_VHO);
TT_mu_value = pd.mu;
TT_sigma_value = pd.sigma;

end
