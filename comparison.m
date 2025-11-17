%%%%%%%%%%%%%%%%%%%预设%%%%%%%%%%%%%%%%%%%%
Phi=180;%目标相位
theta_in=60; % ZOA入射角
theta_xy_range = linspace(-180, 180, 361); %
theta_target=0; % ZOD出射角
phi_in=10; % AOA方位角假设为0
phi_out=180; % AOD方位角假设为0
phi_target=phi_out;
theta_out=theta_target;
% 参数初始化
f=6e9; % 频率6 GHz
lambda=3e8/f; % 波长
omega=2*pi*f; % 角频率
miu=4*pi*1e-7; % 真空磁导率
epsilon=8.854e-12; % 真空介电常数
eta=377;%自由空间波阻抗
k=2*pi/lambda; % 波数
RIS_size=1; % RIS阵列大小 (32x32元件)
d=lambda/2; % RIS单元间距 (半波长)
% 初始化RIS元件的相位调制矩阵
[x,y]=meshgrid(1:RIS_size,1:RIS_size);
dx=(x-1) * d; % 每个元件的x方向位置
dy=(y-1) * d; % 每个元件的y方向位置
dz=zeros(size(dx)); % 假设RIS在平面上
zeta=45;%极化方向
% 定义入射方向向量
r_in = [sind(theta_in) * cosd(phi_in), sind(theta_in) * sind(phi_in), cosd(theta_in)];
r_target = [sind(theta_target) * cosd(phi_target), sind(theta_target) * sind(phi_target), cosd(theta_target)];
r_out = [sind(theta_out) * cosd(phi_out), sind(theta_out) * sind(phi_out), cosd(theta_out)];
h;
figure
for coordinate=1:2
    % figure
    subplot(1,2,coordinate)
    for type=1:4
        switch type
            case 1


                %%%%%%%%%Dual-polarization Metasurface%%%%%%%%
                modelname='DM';
                Fvv=zeros(1,length(theta_xy_range));
                Fvh=zeros(1,length(theta_xy_range));
                Fhv=zeros(1,length(theta_xy_range));
                Fhh=zeros(1,length(theta_xy_range));
                Fv=zeros(1,length(theta_xy_range));
                Fh=zeros(1,length(theta_xy_range));
                Gain=zeros(1,length(theta_xy_range));
                for t = 1:length(theta_xy_range)
                    theta_xy = theta_xy_range(t);
                    fvv=zeros(RIS_size,RIS_size);
                    fhh=zeros(RIS_size,RIS_size);
                    fhv=zeros(RIS_size,RIS_size);
                    fvh=zeros(RIS_size,RIS_size);
                    R_ideal = zeros(RIS_size,RIS_size);
                    for i = 1:RIS_size
                        for j = 1:RIS_size

                            R_ideal(i,j) = exp(1j*theta_xy/180*pi);
                            fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                        end
                    end
                    Fv(t)=abs(h_vv*Fvv(t)*cosd(zeta)+h_vh*Fvh(t)*sind(zeta));
                    Fh(t)=abs(h_hh*Fhh(t)*sind(zeta)+h_hv*Fhv(t)*cosd(zeta));
                    Gain(t)=sqrt((Fv(t))^2+(Fh(t))^2);
                    Gain(t)= abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));
                    maxGain=max(Gain);
                    Gain_normalized = Gain/maxGain;
                end

            case 2


                %%%%%%%%Single-polarization Metasurface%%%%%%%
                modelname='SM';
                Fvv=zeros(1,length(theta_xy_range));
                Fvh=zeros(1,length(theta_xy_range));
                Fhv=zeros(1,length(theta_xy_range));
                Fhh=zeros(1,length(theta_xy_range));
                Fv=zeros(1,length(theta_xy_range));
                Fh=zeros(1,length(theta_xy_range));
                Gain=zeros(1,length(theta_xy_range));
                for t = 1:length(theta_xy_range)
                    theta_xy = theta_xy_range(t);
                    fvv=zeros(RIS_size,RIS_size);
                    fhh=zeros(RIS_size,RIS_size);
                    fhv=zeros(RIS_size,RIS_size);
                    fvh=zeros(RIS_size,RIS_size);
                    R_ideal = zeros(RIS_size,RIS_size);
                    for i = 1:RIS_size
                        for j = 1:RIS_size

                            R_ideal(i,j) = exp(1j*theta_xy/180*pi);
                            % fhh(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_out)-(1-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            % fvh(i,j)=1j*((1+R_ideal(i,j))-(1-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            % Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            % Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            fvv(i,j)=1j*((1+R_ideal(i,j))*cosd(theta_in)-(1-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            % fhv(i,j)=-1j*((1+R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(1-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            % Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                        end
                    end
                    Fv(t)=abs(h_vv*Fvv(t)*cosd(zeta));
                    Gain(t)=sqrt((Fv(t))^2);
                    Gain(t)= abs(h_vv*Fvv(t));
                    Gain_normalized = Gain/maxGain;
                end

            case 3


                %%%%%%Dual-polarization Aperture Antenna%%%%%%
                modelname='DAA';
                Fvv=zeros(1,length(theta_xy_range));
                Fvh=zeros(1,length(theta_xy_range));
                Fhv=zeros(1,length(theta_xy_range));
                Fhh=zeros(1,length(theta_xy_range));
                Fv=zeros(1,length(theta_xy_range));
                Fh=zeros(1,length(theta_xy_range));
                Gain=zeros(1,length(theta_xy_range));
                for t = 1:length(theta_xy_range)
                    theta_xy = theta_xy_range(t);
                    fvv=zeros(RIS_size,RIS_size);
                    fhh=zeros(RIS_size,RIS_size);
                    fhv=zeros(RIS_size,RIS_size);
                    fvh=zeros(RIS_size,RIS_size);
                    R_ideal = zeros(RIS_size,RIS_size);
                    for i = 1:RIS_size
                        for j = 1:RIS_size

                            R_ideal(i,j) = exp(1j*theta_xy/180*pi);
                            fhh(i,j)=1j*((R_ideal(i,j))*cosd(theta_out)-(-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            fvh(i,j)=1j*((R_ideal(i,j))-(-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            fvv(i,j)=1j*((R_ideal(i,j))*cosd(theta_in)-(-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            fhv(i,j)=-1j*((R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                        end
                    end
                    Fv(t)=abs(h_vv*Fvv(t)*cosd(zeta)+h_vh*Fvh(t)*sind(zeta));
                    Fh(t)=abs(h_hh*Fhh(t)*sind(zeta)+h_hv*Fhv(t)*cosd(zeta));
                    Gain(t)=sqrt((Fv(t))^2+(Fh(t))^2);
                     Gain(t)= abs(h_vh*Fvh(t)+h_hv*Fhv(t)+h_vv*Fvv(t)+h_hh*Fhh(t));
                    Gain_normalized = Gain/maxGain;
                end

            case 4

                %%%%%Single-polarization Aperture Antenna%%%%%
                modelname='SAA';
                Fvv=zeros(1,length(theta_xy_range));
                Fvh=zeros(1,length(theta_xy_range));
                Fhv=zeros(1,length(theta_xy_range));
                Fhh=zeros(1,length(theta_xy_range));
                Fv=zeros(1,length(theta_xy_range));
                Fh=zeros(1,length(theta_xy_range));
                Gain=zeros(1,length(theta_xy_range));
                for t = 1:length(theta_xy_range)
                    theta_xy = theta_xy_range(t);
                    fvv=zeros(RIS_size,RIS_size);
                    fhh=zeros(RIS_size,RIS_size);
                    fhv=zeros(RIS_size,RIS_size);
                    fvh=zeros(RIS_size,RIS_size);
                    R_ideal = zeros(RIS_size,RIS_size);
                    for i = 1:RIS_size
                        for j = 1:RIS_size

                            R_ideal(i,j) = exp(1j*theta_xy/180*pi);
                            % fhh(i,j)=1j*((R_ideal(i,j))*cosd(theta_out)-(-R_ideal(i,j))*cosd(theta_in))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            % fvh(i,j)=1j*((R_ideal(i,j))-(-R_ideal(i,j))*cosd(theta_out)*cosd(theta_in))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            % Fhh(t) = Fhh(t)+fhh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            % Fvh(t) = Fvh(t)+fvh(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            fvv(i,j)=1j*((R_ideal(i,j))*cosd(theta_in)-(-R_ideal(i,j))*cosd(theta_out))*cosd(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            % fhv(i,j)=-1j*((R_ideal(i,j))*cosd(theta_out)*cosd(theta_in)-(-R_ideal(i,j)))*sind(phi_out-phi_in)*sinc(sind(phi_out)*sind(theta_out)/2+sind(phi_in)*sind(theta_in)/2)*sinc(cosd(phi_out)*sind(theta_out)/2+cosd(phi_in)*sind(theta_in)/2)*pi/2;
                            Fvv(t) = Fvv(t)+fvv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                            % Fhv(t) = Fhv(t)+fhv(i,j)*exp(2j*pi/lambda*(dx(i,j)*(r_in(1)+r_out(1))+dy(i,j)*(r_in(2)+r_out(2))));
                        end
                    end
                    Fv(t)=abs(h_vv*Fvv(t)*cosd(zeta));
        
                    Gain(t)=sqrt((Fv(t))^2);
                    Gain(t)= abs(h_vv*Fvv(t));
                    Gain_normalized = Gain/maxGain;
                end

        end
        %%%%%%%%%%%%%%%%%%%作图%%%%%%%%%%%%%%%%%%%%%%%

        switch coordinate
            case 1
                %直角坐标
                line_c=plot(theta_xy_range, Gain_normalized,'DisplayName',modelname);
                %plot(theta_xy_range, Gain,'HandleVisibility','off');%无图例
                hold on
                grid on
                xlabel('Phase Shift \theta_{x,y} (°)');
                ylabel('Amplitude');
                % title('理想相位调制的辐射方向图');
                lines=findobj(gca,'Type','line');
                lines=flipud(lines);
                legend(lines,{lines.DisplayName},'Location','Best');
            case 2
                %极坐标
                line_p=polarplot(theta_xy_range/180*pi, Gain_normalized,'HandleVisibility','off');
                % line_p=polarplot(theta_xy_range/180*pi, Gain,'DisplayName',modelname);
                hold on
                grid on
                % lines=findobj(gca,'Type','line');
                % lines=flipud(lines);
                % legend(lines,{lines.DisplayName},'Location','BestOutside');
        end
    end
    hold off
end