% 参数设定
SB_r = real(SB);     % S_B 的实部
SB_i = imag(SB);     % S_B 的虚部
SA_abs = abs(SA);    % |S_A|
delta_phi = mod(2*pi/lambda*(dx*(r_in(1)+r_target(1))+dy*(r_in(2)+r_target(2))),2*pi);      % 这是一个 X×Y 的矩阵，表示每个元素的 Δφ_path

% 函数 Q 和 Q'
Q_fun = @(phi, delta_phi) cos(phi - delta_phi)*SB_r + sin(phi - delta_phi)*SB_i;
Qp_fun = @(phi, delta_phi) -sin(phi - delta_phi)*SB_r + cos(phi - delta_phi)*SB_i;

% 求和函数（返回对 Φ 的导数总和）
t_deriv_sum = @(phi) sum(sum( ...
    Qp_fun(phi, delta_phi) + ...
    (Q_fun(phi, delta_phi) .* Qp_fun(phi, delta_phi)) ./ ...
    sqrt(Q_fun(phi, delta_phi).^2 - (SB_r^2 + SB_i^2 - SA_abs^2)) ...
));

t_sum = @(phi) sum(sum( ...
    Q_fun(phi, delta_phi) + ...
    sqrt(Q_fun(phi, delta_phi).^2 - (SB_r^2 + SB_i^2 - SA_abs^2)) ...
));


% 
% 画图查看导数变化
phi_range = linspace(0, 2*pi, 100);
t_deriv_vals = arrayfun(t_deriv_sum, phi_range);
t_vals = arrayfun(t_sum, phi_range);

figure;
plot(phi_range/2/pi*360, t_deriv_vals);
xlabel('\Phi'); ylabel('d(t)/d\Phi sum');

figure;
plot(phi_range/2/pi*360,20*log10(abs(t_vals)));
xlabel('\Phi'); ylabel('t sum');

% 数值求根
phi_star1 = fzero(t_deriv_sum, 0); % 以 0 为初始值
phi_star2 = fzero(t_deriv_sum, pi); % 以 pi 为初始值
disp(['最优Φ = ', num2str(phi_star1*360/2/pi),',',num2str(phi_star2*360/2/pi)]);
