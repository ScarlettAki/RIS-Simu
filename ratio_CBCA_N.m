% 定义参数范围
f = 6e9; % 频率6 GHz
lambda = 3e8/f; % 波长
d = lambda/2; % RIS单元间距 (半波长)

c_ratio_range = linspace(0.1, 1, 10);  % |C_B|/|C_A| 从0.1到0.9
N_range = linspace(1, 100, 100);     % 不同规模的RIS
theta_in=60; % ZOA入射角
theta_out=30; % 观测角
theta_target=30; % 目标角
phi_in=10; % AOA方位角假设为0
phi_out=180; % AOD方位角假设为180
phi_target=180;
CA=1j*((cosd(theta_in)+cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh-h_hv));

r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];

% 初始化结果矩阵
gain_gm = zeros(length(c_ratio_range), length(N_range));
gain_pa = zeros(length(c_ratio_range), length(N_range));
advantage_db = zeros(length(c_ratio_range), length(N_range));

for i = 1:length(c_ratio_range)
    c_ratio = c_ratio_range(i);
    CB=CA*c_ratio;
    for j = 1:length(N_range)
        N = N_range(j);

        [x, y] = meshgrid(0:N-1, 0:N-1);
        dx = x * d;
        dy = y * d;


        current_phase = 2*pi/lambda * (dx*(r_in(1)+r_target(1)) + dy*(r_in(2)+r_target(2)));
        D = sum(exp(1j * current_phase(:)));

        gain_gm(i,j) = N*N* abs(CA) + abs(CB) * abs(D);

        psi = current_phase - angle(D);
        gain_pa(i,j) = sum(sqrt(abs(CA)^2 - abs(CB)^2 * sin(psi).^2), 'all') + abs(CB) * abs(D);
        advantage_db(i,j) = 20*log10(gain_gm(i,j) / gain_pa(i,j));
    end
end
figure

semilogx(N_range.^2, advantage_db');
grid on