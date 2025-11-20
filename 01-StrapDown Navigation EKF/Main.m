%% ====================== Load Scenario ====================== %%
clc; clearvars; close all;

% Set default figure background color
set(0, 'defaultfigurecolor', [0 1 0]);

% Add path for reference IMU data
addpath(genpath('RefIMUData'));

% Load reference trajectory data
load('Trajectory.mat');

% Input IMU and Reference files
inputFileName    = 'circle_IMU.txt';      % IMU data file
inputRefFilename = 'circle_REF.txt';      % Reference data file

% Read IMU and GPS data
Read_IMU_GPS;

%% =================== IMU Error Modeling =================== %%
% Conversion constants
millig2mps2 = 9.8/1000;        % milli-g to m/s^2
dph2rps    = pi/180/3600;      % deg per hour to rad/sec

% Noise standard deviations
sigma_acc  = 0.01 * millig2mps2;  % Accelerometer noise (m/s^2)
sigma_gyro = 0.05 * dph2rps;      % Gyroscope noise (rad/s)

% Biases and drifts
bias_Acc    = [0.1; 0.1; 0.1] * millig2mps2;   % accelerometer bias
drift_Omega = [0.1; 0.1; 1] * dph2rps;         % gyro drift

% Generate noisy IMU measurements
noise_Acc   = repmat(bias_Acc, [1, length(Acc)])' + sigma_acc * randn(length(Acc),3);
noise_Omega = repmat(drift_Omega, [1, length(Acc)])' + sigma_gyro * randn(length(Omega),3);

% Add noise to raw measurements
Acc(:,2:4)   = Acc(:,2:4) + noise_Acc;
Omega(:,2:4) = Omega(:,2:4) + noise_Omega;

%% =================== Ground Truth States =================== %%
RefTrajectory   = ReadTrajectoryData(Ref_data); % Load reference trajectory

% Ground truth state vector
State_GT = [RefTrajectory.Lat;
            RefTrajectory.Long;
            RefTrajectory.Alt;
            RefTrajectory.V_NED;
            RefTrajectory.Euler];

%% =================== GPS Error Modeling =================== %%
dt_GPS = 0.1;                      % GPS measurement interval (s)
sigma_v = [1/6e6; 1/6e6; 1];       % GPS noise [lat, long, alt] (deg, deg, m)

% Add Gaussian noise to GPS measurements
GPS.Localiztion = [RefTrajectory.Lat;
                   RefTrajectory.Long;
                   RefTrajectory.Alt] + ...
                  [sigma_v(1)*randn(2,length(RefTrajectory.time));
                   sigma_v(3)*randn(1,length(RefTrajectory.time))];

% GPS velocity (assume perfect from reference)
GPS.Veloctity = RefTrajectory.V_NED;

% Measurement matrix for position-only measurements
H = [1 0 0 0 0 0 0 0 0;
     0 1 0 0 0 0 0 0 0;
     0 0 1 0 0 0 0 0 0];

%% =================== Initial States =================== %%
lat         = GPS.Localiztion(1,1);       % initial latitude
long        = GPS.Localiztion(2,1);       % initial longitude
alt         = GPS.Localiztion(3,1);       % initial altitude
V_l         = RefTrajectory.V_NED(:,1);   % initial velocity
psi         = RefTrajectory.Euler(3,1)';  % initial yaw
teta        = RefTrajectory.Euler(2,1)';  % initial pitch
phi         = RefTrajectory.Euler(1,1)';  % initial roll

% Initialize body-to-local DCM
C_bl(:,:,1) = Euler2DCM([phi,teta,psi]);

% Initial state estimate vector
x_hat_m(:,1) = [lat; long; alt; V_l(:,1); phi; teta; psi];

% Time step
dt = Time(2) - Time(1);

% Ratio between GPS and IMU sampling times
k = dt_GPS / dt;

% Initial error vector
Error(:,1) = [1/6e6; 1/6e6; 1; zeros(6,1)];
dx_hat_p   = Error(:,1);

% Initial covariance
P_p0 = diag([1e-13; 1e-13; 1; 0.003; 0.003; 0.003; 1e-7; 1e-7; 1e-6]);
P_p   = P_p0;

% Counter for GPS updates
l = 0;

% Compute Earth radii
[RN, RM, Re] = Radius(lat(1));

% Compute initial NED position relative to reference
[Pn, Pe, Pd, X, Y, Z] = LLLN2NED(lat, alt, (lat-RefTrajectory.Lat(1)), long-RefTrajectory.Long(1), alt-RefTrajectory.Alt(1), RN, RM);

%% =================== Main INS/GPS EKF Loop =================== %%
for i = 1:length(Time)-1
    
    %% -------- Strapdown Navigation -------- %%
    [RN, RM, Re] = Radius(lat(i));  % Earth radii
    
    % Gravity in NED frame (Down positive)
    g_l = [0; 0; 9.780318 * (Re/(Re+alt(i)))^2 * (1 + 0.0052884*sin(lat(i))^2 - 0.0000059*sin(2*lat(i))^2)];
    
    % Local-level to ECEF DCM
    C_el = [-sin(lat(i))*cos(long(i)), -sin(lat(i))*sin(long(i)), cos(lat(i));
            -sin(long(i)),               cos(long(i)),             0;
            -cos(lat(i))*cos(long(i)),  -cos(lat(i))*sin(long(i)), -sin(lat(i))];
    
    % Earth rotation rates
    w_ei = [0; 0; 7.292115e-5]; % Earth rotation
    w_le = [cos(lat(i))*V_l(2,i)/((RN+alt(i))*cos(lat(i)));
           -V_l(1,i)/(RM+alt(i));
           -sin(lat(i))*V_l(2,i)/((RN+alt(i))*cos(lat(i)))];
    
    % Total angular rate in body frame
    w_li = C_el * w_ei + w_le;
    
    % Convert measured gyro rates to body angular rate
    C_pqr2l = [1, sin(phi(i))*tan(teta(i)), cos(phi(i))*tan(teta(i));
               0, cos(phi(i)),             -sin(phi(i));
               0, sin(phi(i))/cos(teta(i)), cos(phi(i))/cos(teta(i))];
    
    w_bl = C_pqr2l * (Omega(i,2:4)' - C_bl(:,:,i)'*w_li);
    
    % Update Euler angles
    phi(i+1)   = phi(i) + w_bl(1)*dt;
    teta(i+1)  = teta(i) + w_bl(2)*dt;
    psi(i+1)   = psi(i) + w_bl(3)*dt;
    
    % Update body-to-local DCM
    C_bl(:,:,i+1) = Euler2DCM([phi(i+1), teta(i+1), psi(i+1)])';
    
    % Velocity update using strapdown kinematics
    dV_l = C_bl(:,:,i+1)*Acc(i,2:4)' + g_l - skew(w_le+2*C_el*w_ei)*V_l(:,i);
    V_l(:,i+1) = V_l(:,i) + dV_l*dt;
    
    % Position update in geodetic coordinates
    dlat  = V_l(1,i+1)/(RM+alt(i));
    dlong = V_l(2,i+1)/((RN+alt(i))*cos(lat(i)));
    dalt  = -V_l(3,i+1);
    
    lat(i+1)  = lat(i) + dlat*dt;
    long(i+1) = long(i) + dlong*dt;
    alt(i+1)  = alt(i) + dalt*dt;
    
    % Update full state vector
    x_hat_m(:,i+1) = [lat(i+1); long(i+1); alt(i+1); V_l(:,i+1); phi(i+1); teta(i+1); psi(i+1)];
    
    %% -------- Error State Propagation -------- %%
    f   = Acc(i,2:4)';
    w   = Omega(i,2:4)';
    df  = bias_Acc*randn(1,1) + sigma_acc*randn(3,1);  % accelerometer noise
    dw  = drift_Omega*randn(1,1) + sigma_gyro*randn(3,1); % gyro noise
    du  = [df; dw];
    
    h    = alt(i+1);
    v_n  = V_l(1,i+1); v_e = V_l(2,i+1); v_d = V_l(3,i+1);
    Lat  = lat(i+1);
    f_n  = C_bl(:,:,i+1)*f;
    
    % State transition matrices
    Fpp = [0, 0, -v_n/(RM+h)^2;
           v_e*sin(Lat)/(cos(Lat)^2*(RN+h)), 0, -v_e/(cos(Lat)*(RN+h)^2);
           0, 0, 0];
    Fpv = [1/(RM+h), 0, 0;
           0, 1/(cos(Lat)*(RN+h)), 0;
           0, 0, -1];
    Fpe = zeros(3,3);
    
    Fvp = [-2*v_e*w_ei(3)*cos(Lat)-v_e^2/((RN+h)*cos(Lat)^2), 0, -v_d*v_n/(RM+h)^2+v_e^2*tan(Lat)/(RN+h)^2;
           2*w_ei(3)*(-v_d*sin(Lat)+v_n*cos(Lat))+v_n*v_e/((RN+h)*cos(Lat)^2), 0, -v_d*v_n/(RM+h)^2-v_e*v_n*tan(Lat)/(RN+h)^2;
           2*v_e*w_ei(3)*sin(Lat), 0, v_n^2/(RM+h)^2+v_e^2/(RN+h)^2-2*g_l(3)/(Re+h)];
    
    Fvv = [v_d/(RM+h), -2*v_e*tan(Lat)/(RN+h)-2*w_ei(3)*sin(Lat), v_n/(RM+h);
           2*w_ei(3)*sin(Lat)+v_e*tan(Lat)/(RN+h), v_d/(RN+h)+v_n*tan(Lat)/(RN+h), 2*w_ei(3)*cos(Lat)+v_e*tan(Lat)/(RN+h);
          -2*v_n/(RM+h), -2*w_ei(3)*cos(Lat)-2*v_e/(RN+h), 0];
    
    Fve = [0, f_n(3), -f_n(2);
           -f_n(3), 0, f_n(1);
           f_n(2), -f_n(1), 0];
    
    Fep = [w_ei(3)*sin(Lat), 0, v_e/(RN+h)^2;
           0, 0, -v_n/(RM+h)^2;
           w_ei(3)*cos(Lat)+v_e/((RN+h)*cos(Lat)^2), 0, -v_e*tan(Lat)/(RN+h)^2];
    
    Fev = [0, -1/(RN+h), 0;
           1/(RM+h), 0, 0;
           0, tan(Lat)/(RN+h), 0];
    
    Fee = [0, w_li(3), -w_li(2);
           -w_li(3), 0, w_li(1);
           w_li(2), -w_li(1), 0];
    
    F = [Fpp, Fpv, Fpe;
         Fvp, Fvv, Fve;
         Fep, Fev, Fee];
    
    F_k = expm(F*dt);  % Discrete-time state transition
    B   = [zeros(3,3), zeros(3,3);
           C_bl(:,:,i+1), zeros(3,3);
           zeros(3,3), C_bl(:,:,i+1)];
    
    % Propagate error state
    Error(:,i+1) = F_k*Error(:,i) + B*du*dt;
    
    %% -------- Extended Kalman Filter -------- %%
    Q = B*sigma_acc^2*B'*dt;  % Process noise
    
    % GPS update
    if rem(i,k) == 0
        l = l+1;
        R = diag(sigma_v)^2*dt_GPS;  % Measurement noise covariance
        
        % Innovation
        dZ(:,l) = H*x_hat_m(:,i+1) - GPS.Localiztion(:,i+1);
        dx_hat_m(:,l) = Error(:,i+1);
        
        % Covariance prediction
        P_m = F_k*P_p*F_k' + Q;
        
        % Kalman gain
        K = P_m*H'/(H*P_m*H'+R);
        
        % Covariance correction
        dx_hat_p(:,l) = dx_hat_m(:,l) + K*(dZ(:,l)-H*dx_hat_m(:,l));
        P_p = (eye(9) - K*H)*P_m;
        
        % Update state
        x_hat_m(:,i+1) = x_hat_m(:,i+1) - dx_hat_p(:,l);
        [lat(i+1), long(i+1), alt(i+1), V_l(1,i+1), V_l(2,i+1), V_l(3,i+1), phi(i+1), teta(i+1), psi(i+1)] = Update_States(x_hat_m(:,i+1));
        
        % Reset error
        Error(:,i+1) = zeros(9,1);
        
        % GPS position in local NED
        [~,~,~,GPS_X(l), GPS_Y(l), GPS_Z(l)] = LLLN2NED(GPS.Localiztion(1,i+1), GPS.Localiztion(2,i+1), ...
                                                          (GPS.Localiztion(1,i+1)-RefTrajectory.Lat(1)), ...
                                                          GPS.Localiztion(2,i+1)-RefTrajectory.Long(1), ...
                                                          GPS.Localiztion(3,i+1)-RefTrajectory.Alt(1), RN, RM);
        
        % Degree of observability
        P_p_tag(:,:,l)   = inv(sqrt(P_p0))*P_p*inv(sqrt(P_p0));
        P_p_tags(:,:,l)  = length(P_p) * P_p_tag(:,:,l)/trace(P_p_tag(:,:,l));
        Eigenvalue(:,l)  = eig(P_p_tags(:,:,l));
        
    else
        % Only propagate covariance
        P_p = F_k*P_p*F_k' + Q;
    end
    
    % Store standard deviations
    sigmas(:,i+1) = sqrt(diag(P_p));
    
    % Position relative to reference
    [Pn(i+1), Pe(i+1), Pd(i+1), X(i+1), Y(i+1), Z(i+1)] = ...
        LLLN2NED(lat(i+1), alt(i+1), lat(i+1)-RefTrajectory.Lat(1), long(i+1)-RefTrajectory.Long(1), alt(i+1)-RefTrajectory.Alt(1), RN, RM);
    
end

%% =================== IMU Only Dead Reckoning =================== %%
[SD_X, SD_Y, SD_Z] = StrapDown(Acc, Omega, Ref_data, Time);

%% =================== Analyze EKF Results =================== %%
Error_EKF = x_hat_m - State_GT(:,1:end);
Error_norm = norm([RefTrajectory.X(end)-X(end); RefTrajectory.Y(end)-Y(end); RefTrajectory.Z(end)-Z(end)]);

%% =================== Position Plots =================== %%
fig_loc = [100 200 800 400];
figure('rend','painters','pos',fig_loc);
plot3(GPS_X,GPS_Y,GPS_Z,'.g');hold on;
plot3(X, Y, Z, 'r', 'LineWidth', 1.5); hold on;
plot3(RefTrajectory.X, RefTrajectory.Y, RefTrajectory.Z, 'b', 'LineWidth', 2);
title('Estimate vs Ground Truth'); view([-30 86]);
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
legend('$P_{GPS}$', '$P_{Est}$','$P_{GT}$', 'Location', 'northeast', 'Interpreter','latex'); grid on;
%% ----------------- Strapdown results ------------------ %
figure('rend', 'painters', 'pos', fig_loc);
plot3(SD_X,SD_Y,SD_Z, 'r', 'linewidth', 1.5); hold on;
plot3(RefTrajectory.X,RefTrajectory.Y,RefTrajectory.Z, 'b', 'linewidth', 2)
ind(1) = title('Dead Reckoning vs Ground Truth');
ind(2) = ylabel('$Y [m]$');
ind(3) = xlabel('$X [m]$');
ind(4) = zlabel('$Z [m]$');
ind(5) = legend('$P_{DR}$', '$P_{GT}$', 'location', 'northeast');
set(ind, 'Interpreter', 'latex', 'fontsize', 16 );
axis('equal'); grid on;  view([-18 40]); clear ind;

%% ------------------ GPS measurements ------------------ %
figure('rend', 'painters', 'pos', fig_loc);
plot3(GPS_X,GPS_Y,GPS_Z,'.r', 'linewidth', 1.5); hold on;
plot3(RefTrajectory.X,RefTrajectory.Y,RefTrajectory.Z, 'b', 'linewidth', 2)
ind(1) = title('GPS vs Ground Truth');
ind(2) = ylabel('$Y [m]$');
ind(3) = xlabel('$X [m]$');
ind(4) = zlabel('$Z [m]$');
ind(5) = legend('$P_{GPS}$','$P_{GT}$', 'location', 'northeast');
set(ind, 'Interpreter', 'latex', 'fontsize', 16 );
axis('equal'); grid on;  view([-18 40]); clear ind;

%% ------------------ IMU Measurments ------------------- %
figure('rend', 'painters', 'pos', fig_loc);
subplot(2,3,1); plot(Acc(:,1),Acc(:,2), 'linewidth', 3); title('Acc_x', 'fontsize', 11); grid on
subplot(2,3,2); plot(Acc(:,1),Acc(:,3), 'linewidth', 3); title('Acc_y', 'fontsize', 11); grid on
subplot(2,3,3); plot(Acc(:,1),Acc(:,4), 'linewidth', 0.2); title('Acc_z', 'fontsize', 11); grid on
subplot(2,3,4); plot(Omega(:,1),Omega(:,2), 'linewidth', 0.2); title('\omega_x', 'fontsize', 15); grid on
subplot(2,3,5); plot(Omega(:,1),Omega(:,3), 'linewidth', 0.2); title('\omega_y', 'fontsize', 15); grid on
subplot(2,3,6); plot(Omega(:,1),Omega(:,4), 'linewidth', 3); title('\omega_z', 'fontsize', 15); grid on

%% ---------------- p^n Error results ---------------- %
figure('rend', 'painters', 'pos', fig_loc); hold on;
% ----------------------------------- %
subplot(2,1,2); hold on;
plot(Time, Error_EKF(3, :), 'g', 'linewidth', 2);
plot(Time, sigmas(3, :) ,'r--', 'linewidth', 2);
ind(1) = legend('$\delta h$');
ind(2) = ylabel('Altitude [m]');
ind(3) = xlabel('Time [s]'); grid on;
xlim([0 Time(end)]);
% ----------------------------------- %
subplot(2,1,1); hold on;
plot(Time, Error_EKF(1, :), '-', 'linewidth', 1.5);
plot(Time, Error_EKF(2, :), '-', 'linewidth', 1.5);
plot(Time, sigmas(1, :) ,'r--', 'linewidth', 2);
ind(4) = title('$\delta p^n$ vs. time');
ind(5) = legend('$\delta \phi$', '$\delta \lambda$');
ind(6) = ylabel('Angle $[^\circ]$');
set(ind, 'Interpreter', 'latex', 'fontsize', 18 );
xlim([0 Time(end)]); grid on; clear ind;

%% ---------------- v^N Error results ---------------- %
figure('rend', 'painters', 'pos', fig_loc); hold on;
plot(Time, Error_EKF(4, :), '-', 'linewidth', 2);
plot(Time, Error_EKF(5, :), '-', 'linewidth', 2);
plot(Time, Error_EKF(6, :), '-', 'linewidth', 2.5);
ind(1) = xlabel('Time [s]');
ind(2) = ylabel('Velocity $[{m}/{sec}]$');
ind(3) = title('$\delta v^n$ vs. time');
ind(4) = legend('$\delta v_N$', '$\delta v_E$', '$\delta v_D$', 'location', 'southeast');
a = get(gca, 'YTickLabel');
set(gca,'YTickLabel',a,'FontName','Times','fontsize',13);
set(ind, 'Interpreter', 'latex', 'fontsize', 18 );
xlim([0 Time(end)]); grid on; clear ind;

%% -------------- Euler Error results -------------- %
figure('rend', 'painters', 'pos', fig_loc); hold on;
% yyaxis left;
plot(Time, Error_EKF(7, :), '-', 'linewidth', 2);
plot(Time, Error_EKF(8, :), '-', 'linewidth', 2);
ind(1) = ylabel('Angle $[^\circ]$');
yyaxis right;
plot(Time, Error_EKF(9, :), '-', 'linewidth', 2.5);
a = get(gca,'YTickLabel');
set(gca,'YTickLabel',a,'FontName','Times','fontsize',12);
ind(2) = ylabel('Angle $[^\circ]$');
ind(3) = title('Euler angles error vs. time');
ind(4) = xlabel('Time [s]');
ind(5) = legend('$\delta \phi$', '$\delta \theta$',  '$\delta \psi$', 'location', 'southeast');
set(ind, 'Interpreter', 'latex', 'fontsize', 18 );
xlim([0 Time(end)]); grid on; clear ind;

%% ---------------- p^n Observability results ---------------- %
Time_O = dt:dt_GPS:Time(end)-dt_GPS;
figure('rend', 'painters', 'pos', fig_loc); hold on;
% yyaxis left;
plot(Time_O, Eigenvalue(1, :), '-', 'linewidth', 3);
plot(Time_O, Eigenvalue(2, :), '-', 'linewidth', 3);
plot(Time_O, Eigenvalue(3, :), '-', 'linewidth', 3);
ind(1) = ylabel('Degree of $\mathcal{O}$');
ind(2) = title('DoO($p^n$) vs. time');
ind(3) = xlabel('Time [s]');
ind(4) = legend('$\mathcal{O}(\phi)$', '$\mathcal{O}(\lambda)$', '$\mathcal{O}(h)$', 'location', 'southeast');
set(ind, 'Interpreter', 'latex', 'fontsize', 18 );
xlim([0 Time(end)]); grid on; clear ind;

%% ---------------- v^n Observability results ---------------- %

Time_O = dt:dt_GPS:Time(end)-dt_GPS;
figure('rend', 'painters', 'pos', fig_loc); hold on;
% yyaxis left;
plot(Time_O, Eigenvalue(4, :), '-', 'linewidth', 3);
plot(Time_O, Eigenvalue(5, :), '-', 'linewidth', 3);
plot(Time_O, Eigenvalue(6, :), '-', 'linewidth', 3);
ind(1) = ylabel('Degree of $\mathcal{O}$');
ind(2) = title('DoO($v^n$) vs. time');
ind(3) = xlabel('Time [s]');
ind(4) = legend('$\mathcal{O}(v_N)$', '$\mathcal{O}(v_E)$', '$\mathcal{O}(v_D)$', 'location', 'northeast');
set(ind, 'Interpreter', 'latex', 'fontsize', 18 );
xlim([0 Time(end)]); grid on; clear ind;


%% ---------------- t_b^n Observability results ---------------- %

Time_O = dt:dt_GPS:Time(end)-dt_GPS;
figure('rend', 'painters', 'pos', fig_loc); hold on;
% yyaxis left;
plot(Time_O, Eigenvalue(7, :), '-', 'linewidth', 3);
plot(Time_O, Eigenvalue(8, :), '-', 'linewidth', 3);
plot(Time_O, Eigenvalue(9, :), '-', 'linewidth', 3);
ind(1) = ylabel('Degree of $\mathcal{O}$');
ind(2) = title('DoO(Euler) vs. time');
ind(3) = xlabel('Time [s]');
ind(4) = legend('$\mathcal{O}(\phi)$', '$\mathcal{O}(\theta)$', '$\mathcal{O}(\psi)$', 'location', 'northeast');
set(ind, 'Interpreter', 'latex', 'fontsize', 18 );
xlim([0 Time(end)]); grid on; clear ind;