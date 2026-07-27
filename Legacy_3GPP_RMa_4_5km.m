function [TT_mu_value,TT_sigma_value,PPR] = CorrelatedShodowing4FUNn(HOM,HOM2,TTT,TTT2,v)

% HOM=5;
% HOM2=4;
% TTT=3;
% TTT2=4;
% v = 60;

%%%%% GENERATION OF TRANSITION TIMES BASED ON TRACES OF CORRELATED SHADOWING FOR A UE %%%%%   

% HOM and TTT settings, selected according to 3GPP with the following values: 
% HOM = {0, 2, 4, 6, 8, and 10} dB 
% TTT = {0, 320, 640, 1280, 2560, and 5120}.

% Ref for correlated shadowing: 
% Hoon Kim, Youngnam Han, "Enhanced Correlated Shadowing Generation in Channel Simulation", IEEE Communications Letters, Vol. 6, No. 7, pp. 279-281, July 2002

simulation_time= 500; %s, interval of time for which we generate the shadowing trace
T = 150; %ms, sampling interval
Ns= fix(simulation_time/(T/1000)); % number of samples for the shadowing trace
%v = 120; %km/h, UE speed
correlation_distance = 50; % m, depends on the environment
d = (T/1000)*(v/3.6); % m, distance covered in the sampling interval
Ld1= 1.5; %km, initial distance of the UE from the gNB
Ld0= 114+20*log10(3.5)-20*log10(2); % dB, path loss attenutation at the reference distance of 1 km
gammap=3.5; % path loss exponent
Pt=33; % dBm, transmitted power level
SINR_threshold = -5; % in dB
B = 20e6; % Bandwidth in Hz
F = 3; % dB,  Noise fugure of the receiver
kTB = -174 + F + 10*log10(B); % Noise power in dBm
% --- Interference Geometry (Rural Macro Hexagonal Layout) ---
ISD = 4500; % meters

angles = (0:5) * (pi/3) - (pi/6);

gNB_x = ISD * cos(angles);
gNB_y = ISD * sin(angles);

Noise_lin = 10^(kTB/10);
% --- Directional Antenna Parameters (3GPP-inspired horizontal pattern) ---
G_max = 14;       % dBi
A_m = 30;         % maxx attenuation
phi_3dB = 65;     % degrees

% Interferers point inward toward serving region
boresight_angles_deg = rad2deg(angles) + 180;
rho_0=2^(-d/correlation_distance); % shadowing correlation at sampling distance
sigma_0=6; % shadowing standard deviation
A=rho_0; % if the process is stationary this term is the same for every slot
B=sqrt(sigma_0*sigma_0*(1-A*A));
% HOM = 10; % dB, handover margin from 0 to 10 dB
% HOM2 = 5; % dB, handover margin for the return handover
% TTT = 3000; % ms, TTT interval from 0 to 5120 ms
TTTn=ceil(TTT/T);
% TTT2 = 5000; % ms, TTT interval from 0 to 5120 ms
TTTn2=ceil(TTT2/T);

transition_time_cumulative=[];
number_of_VHO=[];
ping_pong_VHO=[];
iter = 2000; %100000

for iterate =1:iter

clear ind
clear ind2
clear ind3
clear transition_time
clear VHO
clear VHO2
clear timebetweenVHO1
clear timebetweenVHO2

VHO=[];
VHO2=[];
ind=[];
ind2=[];
ind3=[];
transition_time=[];

VHOindex1 = 1;
VHOindex2 = 1;
timebetweenVHO1 = [];
timebetweenVHO2 = [];
% generation of the correlated shadowing trace for a given UE

S0=randn(1) * sigma_0; %shadowing level in dB at time 0
Shad = zeros(1,Ns); % initialize the shadowing trace
SINR = zeros(1,Ns); % initialize the received SINR trace
Shad_inf = sigma_0 * randn(1,6);

SINR0= -10;

% \beta = Tm/Tu from 1/20 to 1/2.
beta=1/20; % a sort of average over 3 seconds to reduce SINR fluctuations

filteredSINR = zeros(1,Ns);

for i = 1:Ns

    % -------------------------------
    % Serving link correlated shadowing
    % -------------------------------
    if i == 1
        past = S0;
    else
        past = Shad(i-1);
    end

    Shad(i) = A * past + B * randn(1);

    % -------------------------------
    % UE position (radial outward motion)
    % -------------------------------
    ue_x = 1500 + i*d;   % meters
    ue_y = 0;

    % -------------------------------
    % Serving gNB received power
    % -------------------------------
    d_serve_km = max(sqrt(ue_x^2 + ue_y^2)/1000, 0.035);

    P_rx_serve_dBm = Pt ...
    + G_max ...
    - Ld0 ...
    - 10*gammap*log10(d_serve_km) ...
    - Shad(i);

    P_rx_serve_lin = 10^(P_rx_serve_dBm/10);

    % -------------------------------
    % Interference power accumulation
    % -------------------------------
    P_rx_inf_lin_total = 0;

    for k = 1:6

    % correlated shadow evolution
    Shad_inf(k) = A * Shad_inf(k) + B * randn(1);

    d_inf_km = max( ...
        sqrt((ue_x - gNB_x(k))^2 + (ue_y - gNB_y(k))^2)/1000, ...
        0.035);

    % angle from interferer toward UE
    angle_to_ue_deg = atan2d(ue_y - gNB_y(k), ue_x - gNB_x(k));

    % relative angle
    delta_phi = angle_to_ue_deg - boresight_angles_deg(k);

    % wrap to [-180,180]
    delta_phi = mod(delta_phi + 180, 360) - 180;

    % 3GPP horizontal attenuation
    A_H = min(12*(delta_phi/phi_3dB)^2, A_m);

    % directional gain
    G_inf = G_max - A_H;

    P_rx_inf_dBm = Pt ...
        + G_inf ...
        - Ld0 ...
        - 10*gammap*log10(d_inf_km) ...
        - Shad_inf(k);

    P_rx_inf_lin_total = P_rx_inf_lin_total + 10^(P_rx_inf_dBm/10);

end

    % -------------------------------
    % True SINR
    % -------------------------------
    SINR_linear = P_rx_serve_lin / (P_rx_inf_lin_total + Noise_lin);

    SINR(i) = 10*log10(SINR_linear);

    % -------------------------------
    % Existing L3 filtering
    % -------------------------------
    if i == 1
        SINRpassato = SINR0;
    else
        SINRpassato = filteredSINR(i-1);
    end

    filteredSINR(i) = beta*SINR(i) + (1-beta)*SINRpassato;

end

SINR=filteredSINR;  % L3 filtering

ind=crossing(SINR-(SINR_threshold+HOM));
ind3=crossing(SINR-(SINR_threshold+HOM+HOM2));

l2=length(ind);
l3=length(ind3);

Nswitch=1; % if 1 means that we are connected via TN at the beginning (HP); if 0 means we are connected via NTN

VHO=[];
VHO2=[];

for j =1:Ns
    if Nswitch==1
       if ~isempty(find(ind==j))
          jstar=find(ind==j); % crossing time for threshold SINR_threshold+HOM. I can use now ind with jstar
          if ind(jstar) < Ns && SINR(ind(jstar)) - SINR(ind(jstar)+1) > 0 % we have a possible TN to NTN VHO if this condition persists for TTT
             if jstar<l2
             %  if (j>1) && (ind(j)-ind(j-1) > TTTn) % to avoid to reconnect to the TN for a too short time
               if ind(jstar+1)-ind(jstar)> TTTn
                   VHO(VHOindex1)=ind(jstar); % we have a TN to NTN VHO and we save the slot index
                   if VHOindex2 ==1
                      timebetweenVHO1(VHOindex1)=NaN;
                   else
                      timebetweenVHO1(VHOindex1)=VHO(VHOindex1)-VHO2(VHOindex2-1);
                   end
                   VHOindex1=VHOindex1+1;
                   Nswitch=0; % we switch to the other network, NTN
               end
         % end
             else
              %if (jstar>1) && (ind(jstar)-ind(jstar-1) > TTTn) % to avoid to reconnect to the TN for a too short time
                if Ns-ind(jstar)> TTTn
                  VHO(VHOindex1)=ind(jstar); % we have a TN to NTN VHO and we save the slot index
                  if VHOindex2 ==1
                     timebetweenVHO1(VHOindex1)=NaN;
                  else
                     timebetweenVHO1(VHOindex1)=VHO(VHOindex1)-VHO2(VHOindex2-1);
                  end
                  VHOindex1=VHOindex1+1;
                  Nswitch=0; % we switch to the other network, NTN
                end
              %end
             end
          end          
       end
    else   % Nswitch = 0, here we are connected to the NTN and we have to see if we do VHO back to TN
        
        % the back handover needs to use a different HOM to implement the
        % hysteresis.    
        % if we perform the back HO we need to set Nswitch=1
        
       if ~isempty(find(ind3==j))               
          jstar=find(ind3==j); % crossing time for threshold SINR_threshold+HOM+HOM2. I can use now ind with jstar
          
          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
          
          if ind3(jstar) < Ns && SINR(ind3(jstar)) - SINR(ind3(jstar)+1) < 0 % we have a possible NTN to TN VHO if this condition persists for TTT
            if jstar<l3
             % if (jstar>1) && (ind3(jstar)-ind3(jstar-1) > TTTn) % to avoid that oscillations occur in the next interval
                if ind3(jstar+1)-ind3(jstar)> TTTn2
                    VHO2(VHOindex2)=ind3(jstar); % we have a TN to NTN VHO and we save the slot index
                    timebetweenVHO2(VHOindex2)=VHO2(VHOindex2)-VHO(VHOindex1-1);
                    VHOindex2=VHOindex2+1;
                    Nswitch=1; % we switch to the other network, TN
                end
             % end
            else
             %   if (jstar>1) && (ind3(jstar)-ind3(jstar-1) > TTTn) % to avoid to reconnect to the TN for a too short time
                  if Ns-ind3(jstar)> TTTn2
                    VHO2(VHOindex2)=ind3(jstar); % we have a TN to NTN VHO and we save the slot index
                    timebetweenVHO2(VHOindex2)=VHO2(VHOindex2)-VHO(VHOindex1-1);
                    VHOindex2=VHOindex2+1;
                    Nswitch=1; % we switch to the other network, TN
                  end
              %  end
            end
          end     
          
          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      end
    end 
end

ind2=crossing(SINR-SINR_threshold); % to identify instants when the signal is too low so that we have disconnection from TN
for j=1:length(VHO)
    
  if ~isempty(min(find(ind2>VHO(j))))
  %transition_time(j)=min(ind2(min(find(ind2>VHO(j))))-VHO(j),VHO2(min(find(VHO2>VHO(j)))) - VHO(j));
  transition_time(j)=ind2(min(find(ind2>VHO(j))))-VHO(j);
  else
     %if ~isempty(min(find(VHO2>VHO(j))))
  % va escluso il caso in cui non ci sia il prossimo VHO2
     %   transition_time(j)=min(transition_time(j),VHO2(min(find(VHO2>VHO(j)))) - VHO(j));
     %end
     
   transition_time(j) = Ns-VHO(j);
     
  end
end

number_of_VHO=[number_of_VHO,length(VHO)];
ping_pong_VHO=[ping_pong_VHO,length(VHO2)];

transition_time_cumulative =[transition_time_cumulative, transition_time];

if iterate/10000 == fix(iterate/10000)
iterate
end
end

% figure
% plot((1:Ns)*T/1000, filteredSINR)
% title('Examplary SINR trace')
% xlabel('time [s]')
% ylabel('SINR in dB')

%Rate_of_TNtoNTN_HO=sum(number_of_VHO)/iter
%Rate_of_back_HO=sum(ping_pong_VHO)/iter

timeforfitting=transition_time_cumulative*T/1000;
timeforfitting=timeforfitting';
pd = fitdist(timeforfitting,'Normal');

edge=[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5];

% figure
% H2=histogram(ping_pong_VHO, edge,'Normalization','probability');
% % bar(H.BinEdges(1:H.NumBins)+.5,H.Values)
% legend('NTN to TN (back, ping pong)')
% xlabel('number')
% ylabel('probability')
% title('number of ping-pong HO')

%PPR = sum(H2.Values(2:end));
PPR = sum(ping_pong_VHO)/sum(number_of_VHO);
TT_mu_value = pd.mu;
TT_sigma_value = pd.sigma;
%end

%mean(number_of_VHO)
%mean(ping_pong_VHO)

figure;
plot((1:Ns)*T/1000, filteredSINR);
grid on; title('ISD = 4500 else same');
