% 核心功能：从二进制文件中读取波浪谱数据，计算波数和对数谱值，用于海洋波浪谱分析。
% 扩展版本的读取函数，保留所有网格点的个体数据
function [log_wavenumber, log_spectrum_value] = read_bin_all(wsp0, wavenumber_num, min_wavenumber, gridpoint_num)
% wsp0 = fopen('D:\OneDrive\code\research\sea_current\curr_change\1d_curr_1_16_0_0_5\wsp0.bin','rb');
[a]=fread(wsp0);
read_original_data_num = length(a(:,1));
fclose(wsp0);
byte4 = [];
final = [];
pointer = 1;
% xNs = 64;
% yNs = 2;
% gridpoint_num = xNs*yNs;
% wavenumber_num = 94;
% min_wavenumber = 0.14;
i = 0;
j = 0;
while pointer <= read_original_data_num
    byte4 = a(pointer:pointer+3);
    b = typecast(uint8(byte4),'single'); %以四位二进制读取成单精度型
    i = i + 1;
    final(i) = b;
    pointer = pointer + 4;
end
%% 间隔24个数求和，手册指出这24个数为24个方向功率谱值，这里直接进行求和,并对网格点进行逐个计算
read_data_num = length(final(1,:));
pointer2 = 25;
spectrum_value = zeros(gridpoint_num,wavenumber_num);
gridpoint = 1;
while pointer2 <= read_data_num
    j = j + 1; 
    spectrum_value(gridpoint,j) = sum(final(pointer2:pointer2+23))./24; 
    pointer2 = pointer2 + 24;
    if j == wavenumber_num
        j = 0;
        gridpoint = gridpoint + 1;
    end        
end
%% 将网格点的波谱值求平均
spectrum_value_average = zeros(1,wavenumber_num);
for i = 1:wavenumber_num
%   spectrum_value_average(1,i) = sum(spectrum_value(:,i));
    spectrum_value_average(1,i) = sum(spectrum_value(:,i))/gridpoint_num;
end
%% 计算波数间隔，作图
wavenumber = zeros(1,wavenumber_num);
for k = 1:wavenumber_num 
    wavenumber(k) = min_wavenumber;
    min_wavenumber = 1.1*min_wavenumber;
end
% figure;
log_wavenumber = log10(wavenumber);
log_spectrum_value_average = log10(spectrum_value_average);
log_spectrum_value = log10(spectrum_value);
% loglog(wavenumber,spectrum_value_average)
% loglog(wavenumber,spectrum_value_average);
% axis([1e-3 1e4 1e-18 1e5]);
% hold on
%% 与E谱对比
% lkmin = log(1e-3);
% lkmax = log(1e+4);
% dk = (lkmax - lkmin)/(100000);
% wave_number=exp([lkmin:dk:lkmax]);
% Sea = zeros(10, 100001);
% wind_speed = 5;
% % Sea(1, :) = Elfouhaily(wind_speed, wave_number,0);
% % Sea(1, :) = elfouhaily_1d(wave_number, wind_speed);
% theta = 0;
% thetaU = 0;
% Sea(1, :) = elfouhaily_2d(wave_number, theta, thetaU, wind_speed);
% % Sea(1, :) = elfouhaily_1d(wave_number, wind_speed);
% loglog(wave_number,Sea);
% axis([1e-3 1e4 1e-18 1e5]);
% xlabel('波数(rad/m)');
% ylabel('海谱值');
% legend('m4s软件调制谱','E谱')
%% 拟合调制谱
% log_wavenumber = log10(wavenumber);
% log_spectrum_value = log10(spectrum_value);
% log_wavenumber = wavenumber;
% log_spectrum_value = spectrum_value;
end