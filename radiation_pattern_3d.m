theta_in=60; % ZOA入射角
theta_target =30; % 散射角
phi_out_range=linspace(0,360,181); 
theta_out_range=linspace(0,90,181);
phi_in=10; % AOD方位角假设为0
phi_target=180;
% 参数初始化
f=6e9; % 频率6 GHz
lambda=3e8/f; % 波长
RIS_size=32; % RIS阵列大小 (32x32元件)
d_ris=lambda/2; % RIS单元边长 
d=lambda/2; % RIS单元间距 (半波长)
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上

r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];
sigpath=0;
delpath=zeros(RIS_size,RIS_size);
for i = 1:RIS_size
    for j = 1:RIS_size
        delpath(i,j)=2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)));
        sigpath=sigpath+exp(1j*2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));
    end
end

CA=1j*((cosd(theta_in)+cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv+h_hh)+(1+cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh-h_hv))*sinc((sind(phi_target)*sind(theta_target)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_target)*sind(theta_target)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
CB=1j*((cosd(theta_in)-cosd(theta_target))*cosd(phi_target-phi_in)*(h_vv-h_hh)+(1-cosd(theta_in)*cosd(theta_target))*sind(phi_target-phi_in)*(h_vh+h_hv))*sinc((sind(phi_target)*sind(theta_target)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_target)*sind(theta_target)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
phi=angle(CB)+angle(sigpath)+angle(h_vv)-angle(CA)+pi/2;

A=(cosd(theta_target)+cosd(theta_in))*cosd(phi_target-phi_in);
B=(cosd(theta_in)-cosd(theta_target))*cosd(phi_target-phi_in);

Fvv=zeros(length(phi_out_range),length(theta_out_range));
Fvh=zeros(length(phi_out_range),length(theta_out_range));
Fhv=zeros(length(phi_out_range),length(theta_out_range));
Fhh=zeros(length(phi_out_range),length(theta_out_range));
Fv=zeros(length(phi_out_range),length(theta_out_range));
Fh=zeros(length(phi_out_range),length(theta_out_range));
Gain=zeros(length(phi_out_range),length(theta_out_range));

for u=1:length(phi_out_range)
for t = 1:length(theta_out_range)
    theta_out = theta_out_range(t);
    phi_out=phi_out_range(u);

    r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];

    fvv=zeros(RIS_size,RIS_size);
    fhh=zeros(RIS_size,RIS_size);
    fhv=zeros(RIS_size,RIS_size);
    fvh=zeros(RIS_size,RIS_size);

    R_ideal = zeros(RIS_size,RIS_size);
    theta_xy= zeros(RIS_size,RIS_size);
    for i = 1:RIS_size
        for j = 1:RIS_size
            % %%%%%%%%%%%%%%%%%%%DM_PA%%%%%%%%%%%%%%%%%%
            [theta_xy]= count_theta_xy(theta_in,theta_target,phi_target-phi_in,angle(CB)+angle(sigpath)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))),h_vv,h_vh,h_hv,h_hh);
            R_ideal(i,j) = exp(1j*theta_xy); 

            % %%%%%%%%%%%DM_GM%%%%%%%%%%%%%%%%%%
            % R_ideal(i,j) = exp(1j*angle(CB)+1j*angle(sigpath)-1j*angle(CA)-2j*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2))));

            % %%%%%%%%%%%%SM_GM%%%%%%%%%%%%%%%% 
            % phi=angle(CB)+angle(sigpath)+angle(h_vv)-angle(CA)+pi/2;
            % theta_xy=phi-angle(h_vv)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-pi/2;
            % R_ideal(i,j) = exp(1j*theta_xy);


            %%%%%%%%%%%%SM_PA%%%%%%%%%%%%%%%%%%
            % phi=angle(CB)+angle(sigpath)+angle(h_vv)-angle(CA)+pi/2;
            % theta_xy=phi-angle(h_vv)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-pi/2+asin(B/A*sin(phi-angle(h_vv)-2*pi/lambda*(dx(i,j)*(r_in(1)+r_target(1))+dy(i,j)*(r_in(2)+r_target(2)))-pi/2));
            % R_ideal(i,j) = exp(1j*theta_xy);


            fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            Fhh(t,u) = Fhh(t,u)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fvh(t,u) = Fvh(t,u)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));


            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc((sind(phi_out)*sind(theta_out)+sind(phi_in)*sind(theta_in))*d_ris/lambda)*sinc((cosd(phi_out)*sind(theta_out)+cosd(phi_in)*sind(theta_in))*d_ris/lambda)*pi*2*d_ris*d_ris/lambda/lambda;
            Fvv(t,u) = Fvv(t,u)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
            Fhv(t,u) = Fhv(t,u)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
        end
    end

     Fv(t,u)=abs(h_vv*Fvv(t,u)+h_vh*Fvh(t,u));
     Fh(t,u)=abs(h_hh*Fhh(t,u)+h_hv*Fhv(t,u));
     Gain(t,u)=abs(h_vh*Fvh(t,u)+h_hv*Fhv(t,u)+h_vv*Fvv(t,u)+h_hh*Fhh(t,u));
end
end




% 创建球坐标网格
[PHI, THETA] = meshgrid(deg2rad(phi_out_range), deg2rad(theta_out_range));
Gain_dB=20*log10(Gain);
% Gain_normalized = (Gain - min(Gain(:))) / (max(Gain(:)) - min(Gain(:)));
% Gain_normalized = (Gain_dB - min(Gain_dB(:))) / (max(Gain_dB(:)) - min(Gain_dB(:)));
% Gain_normalized=Gain_dB;
% Gain_normalized=Gain/max(Gain(:));
Gain_normalized=Gain;
% Gain_normalized=Gain_dB/max(Gain_dB(:));

% 找到共同的颜色范围
common_min = min(Gain_dB(:));
common_max = max(Gain_dB(:));

% 设置一个合适的范围，避免负值问题
% 比如将最小值限制在最大值-60dB以内
color_min = 0;
color_max = common_max;


% 转换为笛卡尔坐标
x = Gain_normalized .* sin(THETA) .* cos(PHI);
y = Gain_normalized .* sin(THETA) .* sin(PHI);
z = Gain_normalized .* cos(THETA);


% 绘制增益分布
figure
surf(x, y, z,Gain_dB,'EdgeColor', 'none')   % 隐藏网格线
axis equal
colormap('jet')            % 设置颜色映射
%colorbar                   % 显示颜色条
view(40, 30)               % 设置视角（方位角40°, 仰角30°）
% hold on
clim([color_min, color_max]);
shading interp  % 平滑着色
% % 添加球坐标轴和网格线
% % 绘制经线（方位角固定，俯仰角变化）
% phi_lines = deg2rad(0:30:330);  % 每30度一条经线
% theta_line = deg2rad(0:0.5:90); % 高分辨率俯仰角
% 
% for i = 1:length(phi_lines)
%     r_line = 1 * ones(size(theta_line));  % 使用最大半径
%     x_line = r_line .* sin(theta_line) * cos(phi_lines(i));
%     y_line = r_line .* sin(theta_line) * sin(phi_lines(i));
%     z_line = r_line .* cos(theta_line);
% 
%     % 绘制经线
%     plot_phi=plot3(x_line, y_line, z_line, 'k--', 'LineWidth', 0.5);
%     plot_phi.Color(4)=0.3;
% 
%     % 添加方位角标签（在赤道位置）
%     if theta_line(end) > deg2rad(10)  % 确保标签在可见位置
%         text(x_line(end)*1.05, y_line(end)*1.05, 0, ...
%              sprintf('%d°', round(rad2deg(phi_lines(i)))), ...
%              'FontSize', 8, 'HorizontalAlignment', 'center')
%     end
% end
% 
% % 绘制纬线（俯仰角固定，方位角变化）
% theta_lines = deg2rad(0:15:90);  % 每15度一条纬线
% phi_line = deg2rad(0:0.5:360);   % 高分辨率方位角
% 
% for i = 1:length(theta_lines)
%     r_line = 1 * ones(size(phi_line));  % 使用最大半径
%     x_line = r_line * sin(theta_lines(i)) .* cos(phi_line);
%     y_line = r_line * sin(theta_lines(i)) .* sin(phi_line);
%     z_line = r_line * cos(theta_lines(i));
% 
%     % 绘制纬线
%     plot_theta=plot3(x_line, y_line, z_line, 'k--', 'LineWidth', 0.5);
%     plot_theta.Color(4)=0.3;
% 
%     % 添加俯仰角标签（在0°方位位置）
%     if phi_line(1) == 0 && rad2deg(theta_lines(i))~=90
%         text(x_line(1)*1.05, 0, z_line(1)*1.05, ...
%              sprintf('%d°', round(rad2deg(theta_lines(i)))), ...
%              'FontSize', 8, 'HorizontalAlignment', 'center')
%     end
% end
% 
% % 设置视角和标签
% view(160, 45)  % 设置视角
% colormap(jet)  % 颜色映射
% 
% 
set(gcf, 'Color', 'white') % 背景色为白
% 
% % 添加轴箭头
% quiver3(0, 0, 0,1.5, 0, 0, 'k', 'LineWidth', 1, 'MaxHeadSize', 0.2)
% quiver3(0, 0, 0, 0, 1.5, 0, 'k', 'LineWidth', 1, 'MaxHeadSize', 0.2)
% quiver3(0, 0, 0, 0, 0, 1.5, 'k', 'LineWidth', 1, 'MaxHeadSize', 0.2)
% 
% % 添加轴标签
% text(1.5, 0, 0, '\phi=0', 'FontSize', 10)
% text(0, 1.4, 0, '\phi=\pi/2', 'FontSize', 10)
% text(0, 0, 1.5, '\theta', 'FontSize', 10)
% set(gca, 'Visible', 'off')  % 隐藏坐标轴
grid off
set(gca, 'XTick', [], 'XTickLabel', []);
set(gca, 'YTick', [], 'YTickLabel', []);
set(gca, 'ZTick', [], 'ZTickLabel', []);


ylim([-max(max(Gain_normalized))/4 max(max(Gain_normalized))/4]);

% hold off
% 
% 
% c=colorbar('Location', 'eastout');  % 颜色条
% c.Position(3) = 0.02; % 减小宽度
% c.Position(4) = 0.6;  % 减小高度

%%创建投影
Gain_normalized=Gain_dB;
[PHI, THETA] = meshgrid(deg2rad(phi_out_range), deg2rad(theta_out_range));
X = THETA .* cos(PHI);
Y = THETA .* sin(PHI);
Z = Gain_normalized;
% 绘制
figure
% ax2=subplot(1,2,2);
pcolor(X, Y, Z);
shading interp  % 平滑着色
axis equal
set(gca, 'Visible', 'off') 
colormap('jet')            % 设置颜色映射
% title('极坐标热图')
hold on
%画辅助线
phi_line=0:45:315;
for i=1:length(phi_line)
    x_line=[0,max(THETA)*cosd(phi_line(i))];
    y_line=[0,max(THETA)*sind(phi_line(i))];
    plot(x_line,y_line,'w--');
text(x_line(end)*1.2, y_line(end)*1.1, 0, ...
['\phi=',sprintf( '%d°', phi_line(i))], ...
'FontSize', 8, 'HorizontalAlignment', 'center')
end
theta_line=pi/6:pi/6:pi/3;
for i=1:length(theta_line)
    th=linspace(0,360,100);
    x_circle=theta_line(i)*cosd(th);
    y_circle=theta_line(i)*sind(th);
    plot(x_circle,y_circle,'w--');
    text(x_circle(end)*1.1+0.2, y_circle(end)*1.1+0.1, 0, ...
['\theta=',sprintf( '%d°', round(rad2deg(theta_line(i))))], ...
'FontSize', 8, 'HorizontalAlignment', 'center','Color','[1,1,1]')
end


clim([color_min, color_max]);

c=colorbar;  % 颜色条
% c.Position(3) = 0.02; % 减小宽度
% c.Position(4) = 0.6;  % 减小高度

% c.Label.String='';
% c.Label.Position = [0.5, 1.05, 0];
% c.Label.Rotation=0;
% c.Label.VerticalAlignment = 'top'; 
% c.Label.HorizontalAlignment = 'center';
% 在 colorbar 上方居中添加标题

% 
% % 将colorbar刻度按dB显示
% numTicks = 6; % 你可以改多或少
% cb_ticks_linear = linspace(clim_range(1)+1, clim_range(2), numTicks); % 线性刻度
% cb_ticks_db = 20*log10(cb_ticks_linear); % 转换为dB
% set(c, 'Ticks', cb_ticks_linear, 'TickLabels', arrayfun(@(x) sprintf('%.0f', x), cb_ticks_db, 'UniformOutput', false));
% 
% 取出所有标签
labels = c.TickLabels;

% 删除第一个（最下面的）
labels{1} = '';

% 重新赋值
c.TickLabels = labels;

pos = c.Position;
ctext=annotation('textbox', [pos(1), pos(2)+pos(4), pos(3),0], ...
    'String', 'dB', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'EdgeColor', 'none');
ctext.Position=[pos(1), pos(2)+pos(4), pos(3),-0.01];