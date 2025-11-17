
% 角度和方向向量
theta_out_range = linspace(0, 89, 179); % 散射角
theta_in=60; % ZOA入射角
phi_in=0; % AOA方位角假设为0
phi_out=0; % AOD方位角假设为0
phi_target=0;
p1='h';

figure;
theta_target=50; % ZOD出射角
p2='real';
Gain=radiation_pattern(theta_in,theta_target,phi_in,phi_out,phi_target,p1,p2);
plot(theta_out_range, 10 * log10(Gain),'--','Color',[0 0.4470 0.7410]);
hold on

p2='ideal';
Gain=radiation_pattern(theta_in,theta_target,phi_in,phi_out,phi_target,p1,p2);
plot(theta_out_range, 10 * log10(Gain),'Color',[0 0.4470 0.7410]);
hold on

theta_target=30; % ZOD出射角
p2='real';
Gain=radiation_pattern(theta_in,theta_target,phi_in,phi_out,phi_target,p1,p2);
plot(theta_out_range, 10 * log10(Gain),'--','Color',[0.8500 0.3250 0.0980]);
hold on

p2='ideal';
Gain=radiation_pattern(theta_in,theta_target,phi_in,phi_out,phi_target,p1,p2);
plot(theta_out_range, 10 * log10(Gain),'Color',[0.8500 0.3250 0.0980]);
hold on

xlabel('出射角度 \theta_{out} (°)');
ylabel('增益 (dB)');
title('辐射方向图');
legend('Non ideal 50°','Ideal 50°','Non ideal 30°','Ideal 30°');
grid on;
hold off


% figure
% p1='v';
% theta_target=50; % ZOD出射角
% p2='real';
% Gain1=radiation_pattern(theta_in,theta_target,phi_in,phi_out,phi_target,p1,p2);
% plot(theta_out_range, 20 * log10(Gain1),'r');
% hold on
% 
% p1='h';
% Gain2=radiation_pattern(theta_in,theta_target,phi_in,phi_out,phi_target,p1,p2);
% plot(theta_out_range, 20 * log10(Gain2),'--','Color',[0 0.4470 0.7410]);
% hold on
% 
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('辐射方向图');
% legend('Non ideal vertical','Non ideal horizontal');
% grid on;
% hold off
% 
% figure
% 
% plot(theta_out_range, 20 * log10(sqrt(Gain1.^2+Gain2.^2)),'r');
% 
% xlabel('出射角度 \theta_{out} (°)');
% ylabel('增益 (dB)');
% title('辐射方向图');
% 
% grid on;
% hold off
