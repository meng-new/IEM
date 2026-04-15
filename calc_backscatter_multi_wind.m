% 这个代码系统地研究不同风速条件下海面HH极化后向散射系数的变化规律（单站配置）
% 所有计算都在无海流条件下进行
% 修复说明：在每个网格点调用 createFit2 前，先过滤 NaN/Inf，
%           若有效点不足2个则跳过该网格点（记为 NaN），避免 fit 报错。
% 
% 修改说明：角度参数和雷达频率已在文件开头统一设置，所有模块共用。
%           保存结果时，自动创建包含入射角和方位角数值的子文件夹。
%           重命名文件：calc_backscatter_multi_wind_angle_aware.m

tic;

%% =========================================================================
%% 全局参数设置（角度、雷达频率）—— 只需修改此处即可影响所有模块
%% =========================================================================
% 角度参数（度）
thetaEi_deg = 40;          % 入射天顶角（度）
phiEi_deg   = 0;           % 入射方位角（度）
thetaEs_deg = thetaEi_deg; % 散射天顶角（后向散射时等于入射角）
phiEs_deg   = phiEi_deg + 180;  % 散射方位角（后向散射时为入射角+180°）

% 雷达频率（Hz）—— 原模块1使用1.26 GHz，其余使用5.6 GHz，现统一为5.6 GHz
% 如需恢复模块1的原始频率，可在模块1内部临时覆盖该变量
radar_freq = 1.26e9;       % 5.6 GHz

% 转换为弧度供计算使用
thetaEi = thetaEi_deg * pi/180;
thetaEs = thetaEs_deg * pi/180;
phiEi   = phiEi_deg   * pi/180;
phiEs   = phiEs_deg   * pi/180;

%% =========================================================================
%% 创建保存结果的子文件夹（包含入射角和方位角信息）
%% =========================================================================
baseFolder = 'F:\6、董璐萌IEM\5、整理好的程序文件夹\2、单站流场调制后向尝试代码\第17版（angleThetaEsHhDiffWind.m）\计算结果\';
angleFolderName = sprintf('后向散射_不同风速_入射角%.2f度_方位角%d度', thetaEi_deg, phiEi_deg);
saveFolder = fullfile(baseFolder, angleFolderName);
if ~exist(saveFolder, 'dir')
    mkdir(saveFolder);
end
fprintf('计算结果将保存到：%s\n', saveFolder);

%% =========================================================================
%% 模块1：风速3m/s，无流
%% =========================================================================
close all;  % 只关闭图形，不清除工作区变量

inci_wave_freq = radar_freq;  % 使用统一频率，如需单独设置可在此处覆盖
lightspeed     = 3e8;
inci_wave_len  = lightspeed / inci_wave_freq;
ki             = 2*pi / inci_wave_len;

[PermittivityRel, PermittivityImg] = DebyeComplexPermittivity(inci_wave_freq);
sr = PermittivityRel - 1j*PermittivityImg;
ur = 1;

% 计算调制谱积分网格
dphi = 0.01;
phi  = -pi : dphi : pi;
dk_s = 0.1;
k_s  = (0.4*ki) : dk_s : (10*ki);
[k_s, phi] = meshgrid(k_s, phi);

wsp0 = fopen('F:\6、董璐萌IEM\1、data\wind_current_folders_Opening_topic_2025-12-24\wind_3_curr_0\wsp\wsp0.bin', 'rb');
[log_wavenumber, log_spectrum_value] = read_bin_all(wsp0, 84, 0.389, 1);
[spectrum_num, ~] = size(log_spectrum_value);

scatter_angle_hh_result_diffpoint     = NaN(spectrum_num, 1);
scatter_angle_hh_result_diffpoint_org = NaN(spectrum_num, 1);

for j = 1:spectrum_num
    log_spectrum_value_onepoint = log_spectrum_value(j, :);
    
    valid_idx = isfinite(log_spectrum_value_onepoint);
    if sum(valid_idx) < 2
        warning('模块1 第%d个网格点有效谱数据不足，跳过。', j);
        continue;
    end
    
    modulation_wavespectrum = createFit2(log_wavenumber(valid_idx), ...
                                         log_spectrum_value_onepoint(valid_idx));
    
    log_k_s  = log10(k_s);
    aa       = modulation_wavespectrum(log_k_s);
    aa       = aa';
    [aaaa, bbbb] = size(k_s);
    aaa      = reshape(aa, aaaa, bbbb);
    mod_spectrum = 10.^aaa;
    
    sigma_c_pre  = (k_s.*sin(phi)).^2 .* mod_spectrum .* k_s * dk_s .* dphi;
    sigma_c      = sqrt(sum(sigma_c_pre(:)));
    if sigma_c < 1e-4; sigma_c = 1e-4; end
    
    sigma_hight  = mod_spectrum .* k_s .* dk_s .* dphi;
    rms_surface  = sqrt(sum(sigma_hight(:)));
    rms_mod_current = rms_surface;
    
    slope_max  = 2 * sigma_c;
    slope_step = slope_max / 100;
    Zx = -0.2 : slope_step : slope_max;
    Zy = -slope_max : slope_step : slope_max;
    [Zx, Zy] = meshgrid(Zx, Zy);
    
    D0       = (1 + Zx.^2 + Zy.^2).^(-0.5);
    thetaEiLo = acos((cos(thetaEi) + Zx.*sin(thetaEi)) .* D0);
    
    kix = ki .* sin(thetaEiLo) .* cos(phiEi);
    kiy = ki .* sin(thetaEiLo) .* sin(phiEi);
    ksx = ki .* sin(thetaEs)   .* cos(phiEs);
    ksy = ki .* sin(thetaEs)   .* sin(phiEs);
    k5  = ksx - kix;
    k6  = ksy - kiy;
    k   = sqrt(k5.^2 + k6.^2);
    
    log_k        = log10(k);
    aa           = modulation_wavespectrum(log_k);
    aa           = aa';
    aaa          = reshape(aa, size(k));
    mod_spectrum_k = 10.^aaa;
    power_spectrum = mod_spectrum_k .* k;
    
    [sigma_hh, sigma_hh_org] = modCuSpectrumJuanjiHh(sr, thetaEiLo, thetaEs, ...
                                phiEi, phiEs, ki, rms_mod_current, power_spectrum);
    
    scatter_angle_hh_result_diffpoint(j, 1)     = sigma_hh;
    scatter_angle_hh_result_diffpoint_org(j, 1) = sigma_hh_org;
end

diff_theta = thetaEi * 180/pi;
hh_result_backscatter_curr_0_wind_3     = scatter_angle_hh_result_diffpoint;
hh_result_backscatter_curr_0_wind_3_org = scatter_angle_hh_result_diffpoint_org;
save(fullfile(saveFolder, 'hh_result_backscatter_curr_0_wind_3.mat'), ...
     'diff_theta', 'hh_result_backscatter_curr_0_wind_3', 'hh_result_backscatter_curr_0_wind_3_org');

%% =========================================================================
%% 模块2：风速5m/s，无流
%% =========================================================================
close all;

inci_wave_freq = radar_freq;
lightspeed     = 3e8;
inci_wave_len  = lightspeed / inci_wave_freq;
ki             = 2*pi / inci_wave_len;

[PermittivityRel, PermittivityImg] = DebyeComplexPermittivity(inci_wave_freq);
sr = PermittivityRel - 1j*PermittivityImg;
ur = 1;

dphi = 0.01;
phi  = -pi : dphi : pi;
dk_s = 0.1;
k_s  = (0.4*ki) : dk_s : (10*ki);
[k_s, phi] = meshgrid(k_s, phi);

wsp0 = fopen('F:\6、董璐萌IEM\1、data\wind_current_folders_Opening_topic_2025-12-24\wind_5_curr_0\wsp\wsp0.bin', 'rb');
[log_wavenumber, log_spectrum_value] = read_bin_all(wsp0, 94, 0.140, 1);
[spectrum_num, ~] = size(log_spectrum_value);

scatter_angle_hh_result_diffpoint     = NaN(spectrum_num, 1);
scatter_angle_hh_result_diffpoint_org = NaN(spectrum_num, 1);

for j = 1:spectrum_num
    log_spectrum_value_onepoint = log_spectrum_value(j, :);
    
    valid_idx = isfinite(log_spectrum_value_onepoint);
    if sum(valid_idx) < 2
        warning('模块2 第%d个网格点有效谱数据不足，跳过。', j);
        continue;
    end
    
    modulation_wavespectrum = createFit2(log_wavenumber(valid_idx), ...
                                         log_spectrum_value_onepoint(valid_idx));
    
    log_k_s  = log10(k_s);
    aa       = modulation_wavespectrum(log_k_s);
    aa       = aa';
    [aaaa, bbbb] = size(k_s);
    aaa      = reshape(aa, aaaa, bbbb);
    mod_spectrum = 10.^aaa;
    
    sigma_c_pre = (k_s.*sin(phi)).^2 .* mod_spectrum .* k_s * dk_s .* dphi;
    sigma_c     = sqrt(sum(sigma_c_pre(:)));
    if sigma_c < 1e-4; sigma_c = 1e-4; end
    
    sigma_hight  = mod_spectrum .* k_s .* dk_s .* dphi;
    rms_surface  = sqrt(sum(sigma_hight(:)));
    rms_mod_current = rms_surface;
    
    slope_max  = 2 * sigma_c;
    slope_step = slope_max / 100;
    Zx = -0.2 : slope_step : slope_max;
    Zy = -slope_max : slope_step : slope_max;
    [Zx, Zy] = meshgrid(Zx, Zy);
    
    D0        = (1 + Zx.^2 + Zy.^2).^(-0.5);
    thetaEiLo = acos((cos(thetaEi) + Zx.*sin(thetaEi)) .* D0);
    
    kix = ki .* sin(thetaEiLo) .* cos(phiEi);
    kiy = ki .* sin(thetaEiLo) .* sin(phiEi);
    ksx = ki .* sin(thetaEs)   .* cos(phiEs);
    ksy = ki .* sin(thetaEs)   .* sin(phiEs);
    k5  = ksx - kix;
    k6  = ksy - kiy;
    k   = sqrt(k5.^2 + k6.^2);
    
    log_k          = log10(k);
    aa             = modulation_wavespectrum(log_k);
    aa             = aa';
    aaa            = reshape(aa, size(k));
    mod_spectrum_k = 10.^aaa;
    power_spectrum = mod_spectrum_k .* k;
    
    [sigma_hh, sigma_hh_org] = modCuSpectrumJuanjiHh(sr, thetaEiLo, thetaEs, ...
                                phiEi, phiEs, ki, rms_mod_current, power_spectrum);
    
    scatter_angle_hh_result_diffpoint(j, 1)     = sigma_hh;
    scatter_angle_hh_result_diffpoint_org(j, 1) = sigma_hh_org;
end

diff_theta = thetaEi * 180/pi;
hh_result_backscatter_curr_0_wind_5     = scatter_angle_hh_result_diffpoint;
hh_result_backscatter_curr_0_wind_5_org = scatter_angle_hh_result_diffpoint_org;
save(fullfile(saveFolder, 'hh_result_backscatter_curr_0_wind_5.mat'), ...
     'diff_theta', 'hh_result_backscatter_curr_0_wind_5', 'hh_result_backscatter_curr_0_wind_5_org');

%% =========================================================================
%% 模块3：风速8m/s，无流
%% =========================================================================
close all;

inci_wave_freq = radar_freq;
lightspeed     = 3e8;
inci_wave_len  = lightspeed / inci_wave_freq;
ki             = 2*pi / inci_wave_len;

[PermittivityRel, PermittivityImg] = DebyeComplexPermittivity(inci_wave_freq);
sr = PermittivityRel - 1j*PermittivityImg;
ur = 1;

dphi = 0.01;
phi  = -pi : dphi : pi;
dk_s = 0.1;
k_s  = (0.4*ki) : dk_s : (10*ki);
[k_s, phi] = meshgrid(k_s, phi);

wsp0 = fopen('F:\6、董璐萌IEM\1、data\wind_current_folders_Opening_topic_2025-12-24\wind_8_curr_0\wsp\wsp0.bin', 'rb');
[log_wavenumber, log_spectrum_value] = read_bin_all(wsp0, 104, 0.055, 1);
[spectrum_num, ~] = size(log_spectrum_value);

scatter_angle_hh_result_diffpoint     = NaN(spectrum_num, 1);
scatter_angle_hh_result_diffpoint_org = NaN(spectrum_num, 1);

for j = 1:spectrum_num
    log_spectrum_value_onepoint = log_spectrum_value(j, :);
    
    valid_idx = isfinite(log_spectrum_value_onepoint);
    if sum(valid_idx) < 2
        warning('模块3 第%d个网格点有效谱数据不足，跳过。', j);
        continue;
    end
    
    modulation_wavespectrum = createFit2(log_wavenumber(valid_idx), ...
                                         log_spectrum_value_onepoint(valid_idx));
    
    log_k_s  = log10(k_s);
    aa       = modulation_wavespectrum(log_k_s);
    aa       = aa';
    [aaaa, bbbb] = size(k_s);
    aaa      = reshape(aa, aaaa, bbbb);
    mod_spectrum = 10.^aaa;
    
    sigma_c_pre = (k_s.*sin(phi)).^2 .* mod_spectrum .* k_s * dk_s .* dphi;
    sigma_c     = sqrt(sum(sigma_c_pre(:)));
    if sigma_c < 1e-4; sigma_c = 1e-4; end
    
    sigma_hight  = mod_spectrum .* k_s .* dk_s .* dphi;
    rms_surface  = sqrt(sum(sigma_hight(:)));
    rms_mod_current = rms_surface;
    
    slope_max  = 2 * sigma_c;
    slope_step = slope_max / 100;
    Zx = -0.2 : slope_step : slope_max;
    Zy = -slope_max : slope_step : slope_max;
    [Zx, Zy] = meshgrid(Zx, Zy);
    
    D0        = (1 + Zx.^2 + Zy.^2).^(-0.5);
    thetaEiLo = acos((cos(thetaEi) + Zx.*sin(thetaEi)) .* D0);
    
    kix = ki .* sin(thetaEiLo) .* cos(phiEi);
    kiy = ki .* sin(thetaEiLo) .* sin(phiEi);
    ksx = ki .* sin(thetaEs)   .* cos(phiEs);
    ksy = ki .* sin(thetaEs)   .* sin(phiEs);
    k5  = ksx - kix;
    k6  = ksy - kiy;
    k   = sqrt(k5.^2 + k6.^2);
    
    log_k          = log10(k);
    aa             = modulation_wavespectrum(log_k);
    aa             = aa';
    aaa            = reshape(aa, size(k));
    mod_spectrum_k = 10.^aaa;
    power_spectrum = mod_spectrum_k .* k;
    
    [sigma_hh, sigma_hh_org] = modCuSpectrumJuanjiHh(sr, thetaEiLo, thetaEs, ...
                                phiEi, phiEs, ki, rms_mod_current, power_spectrum);
    
    scatter_angle_hh_result_diffpoint(j, 1)     = sigma_hh;
    scatter_angle_hh_result_diffpoint_org(j, 1) = sigma_hh_org;
end

diff_theta = thetaEi * 180/pi;
hh_result_backscatter_curr_0_wind_8     = scatter_angle_hh_result_diffpoint;
hh_result_backscatter_curr_0_wind_8_org = scatter_angle_hh_result_diffpoint_org;
save(fullfile(saveFolder, 'hh_result_backscatter_curr_0_wind_8.mat'), ...
     'diff_theta', 'hh_result_backscatter_curr_0_wind_8', 'hh_result_backscatter_curr_0_wind_8_org');

%% =========================================================================
%% 模块4：风速10m/s，无流
%% =========================================================================
close all;

inci_wave_freq = radar_freq;
lightspeed     = 3e8;
inci_wave_len  = lightspeed / inci_wave_freq;
ki             = 2*pi / inci_wave_len;

[PermittivityRel, PermittivityImg] = DebyeComplexPermittivity(inci_wave_freq);
sr = PermittivityRel - 1j*PermittivityImg;
ur = 1;

dphi = 0.01;
phi  = -pi : dphi : pi;
dk_s = 0.1;
k_s  = (0.4*ki) : dk_s : (10*ki);
[k_s, phi] = meshgrid(k_s, phi);

wsp0 = fopen('F:\6、董璐萌IEM\1、data\wind_current_folders_Opening_topic_2025-12-24\wind_10_curr_0\wsp\wsp0.bin', 'rb');
[log_wavenumber, log_spectrum_value] = read_bin_all(wsp0, 110, 0.035, 1);
[spectrum_num, ~] = size(log_spectrum_value);

scatter_angle_hh_result_diffpoint     = NaN(spectrum_num, 1);
scatter_angle_hh_result_diffpoint_org = NaN(spectrum_num, 1);

for j = 1:spectrum_num
    log_spectrum_value_onepoint = log_spectrum_value(j, :);
    
    valid_idx = isfinite(log_spectrum_value_onepoint);
    if sum(valid_idx) < 2
        warning('模块4 第%d个网格点有效谱数据不足，跳过。', j);
        continue;
    end
    
    modulation_wavespectrum = createFit2(log_wavenumber(valid_idx), ...
                                         log_spectrum_value_onepoint(valid_idx));
    
    log_k_s  = log10(k_s);
    aa       = modulation_wavespectrum(log_k_s);
    aa       = aa';
    [aaaa, bbbb] = size(k_s);
    aaa      = reshape(aa, aaaa, bbbb);
    mod_spectrum = 10.^aaa;
    
    sigma_c_pre = (k_s.*sin(phi)).^2 .* mod_spectrum .* k_s * dk_s .* dphi;
    sigma_c     = sqrt(sum(sigma_c_pre(:)));
    if sigma_c < 1e-4; sigma_c = 1e-4; end
    
    sigma_hight  = mod_spectrum .* k_s .* dk_s .* dphi;
    rms_surface  = sqrt(sum(sigma_hight(:)));
    rms_mod_current = rms_surface;
    
    slope_max  = 2 * sigma_c;
    slope_step = slope_max / 100;
    Zx = -0.2 : slope_step : slope_max;
    Zy = -slope_max : slope_step : slope_max;
    [Zx, Zy] = meshgrid(Zx, Zy);
    
    D0        = (1 + Zx.^2 + Zy.^2).^(-0.5);
    thetaEiLo = acos((cos(thetaEi) + Zx.*sin(thetaEi)) .* D0);
    
    kix = ki .* sin(thetaEiLo) .* cos(phiEi);
    kiy = ki .* sin(thetaEiLo) .* sin(phiEi);
    ksx = ki .* sin(thetaEs)   .* cos(phiEs);
    ksy = ki .* sin(thetaEs)   .* sin(phiEs);
    k5  = ksx - kix;
    k6  = ksy - kiy;
    k   = sqrt(k5.^2 + k6.^2);
    
    log_k          = log10(k);
    aa             = modulation_wavespectrum(log_k);
    aa             = aa';
    aaa            = reshape(aa, size(k));
    mod_spectrum_k = 10.^aaa;
    power_spectrum = mod_spectrum_k .* k;
    
    [sigma_hh, sigma_hh_org] = modCuSpectrumJuanjiHh(sr, thetaEiLo, thetaEs, ...
                                phiEi, phiEs, ki, rms_mod_current, power_spectrum);
    
    scatter_angle_hh_result_diffpoint(j, 1)     = sigma_hh;
    scatter_angle_hh_result_diffpoint_org(j, 1) = sigma_hh_org;
end

diff_theta = thetaEi * 180/pi;
hh_result_backscatter_curr_0_wind_10     = scatter_angle_hh_result_diffpoint;
hh_result_backscatter_curr_0_wind_10_org = scatter_angle_hh_result_diffpoint_org;
save(fullfile(saveFolder, 'hh_result_backscatter_curr_0_wind_10.mat'), ...
     'diff_theta', 'hh_result_backscatter_curr_0_wind_10', 'hh_result_backscatter_curr_0_wind_10_org');

%% =========================================================================
%% 模块5：风速12m/s，无流
%% =========================================================================
close all;

inci_wave_freq = radar_freq;
lightspeed     = 3e8;
inci_wave_len  = lightspeed / inci_wave_freq;
ki             = 2*pi / inci_wave_len;

[PermittivityRel, PermittivityImg] = DebyeComplexPermittivity(inci_wave_freq);
sr = PermittivityRel - 1j*PermittivityImg;
ur = 1;

dphi = 0.01;
phi  = -pi : dphi : pi;
dk_s = 0.1;
k_s  = (0.4*ki) : dk_s : (10*ki);
[k_s, phi] = meshgrid(k_s, phi);

wsp0 = fopen('F:\6、董璐萌IEM\1、data\wind_current_folders_Opening_topic_2025-12-24\wind_12_curr_0\wsp\wsp0.bin', 'rb');
[log_wavenumber, log_spectrum_value] = read_bin_all(wsp0, 112, 0.024, 1);
[spectrum_num, ~] = size(log_spectrum_value);

scatter_angle_hh_result_diffpoint     = NaN(spectrum_num, 1);
scatter_angle_hh_result_diffpoint_org = NaN(spectrum_num, 1);

for j = 1:spectrum_num
    log_spectrum_value_onepoint = log_spectrum_value(j, :);
    
    valid_idx = isfinite(log_spectrum_value_onepoint);
    if sum(valid_idx) < 2
        warning('模块5 第%d个网格点有效谱数据不足，跳过。', j);
        continue;
    end
    
    modulation_wavespectrum = createFit2(log_wavenumber(valid_idx), ...
                                         log_spectrum_value_onepoint(valid_idx));
    
    log_k_s  = log10(k_s);
    aa       = modulation_wavespectrum(log_k_s);
    aa       = aa';
    [aaaa, bbbb] = size(k_s);
    aaa      = reshape(aa, aaaa, bbbb);
    mod_spectrum = 10.^aaa;
    
    sigma_c_pre = (k_s.*sin(phi)).^2 .* mod_spectrum .* k_s * dk_s .* dphi;
    sigma_c     = sqrt(sum(sigma_c_pre(:)));
    if sigma_c < 1e-4; sigma_c = 1e-4; end
    
    sigma_hight  = mod_spectrum .* k_s .* dk_s .* dphi;
    rms_surface  = sqrt(sum(sigma_hight(:)));
    rms_mod_current = rms_surface;
    
    slope_max  = 2 * sigma_c;
    slope_step = slope_max / 100;
    Zx = -0.2 : slope_step : slope_max;
    Zy = -slope_max : slope_step : slope_max;
    [Zx, Zy] = meshgrid(Zx, Zy);
    
    D0        = (1 + Zx.^2 + Zy.^2).^(-0.5);
    thetaEiLo = acos((cos(thetaEi) + Zx.*sin(thetaEi)) .* D0);
    
    kix = ki .* sin(thetaEiLo) .* cos(phiEi);
    kiy = ki .* sin(thetaEiLo) .* sin(phiEi);
    ksx = ki .* sin(thetaEs)   .* cos(phiEs);
    ksy = ki .* sin(thetaEs)   .* sin(phiEs);
    k5  = ksx - kix;
    k6  = ksy - kiy;
    k   = sqrt(k5.^2 + k6.^2);
    
    log_k          = log10(k);
    aa             = modulation_wavespectrum(log_k);
    aa             = aa';
    aaa            = reshape(aa, size(k));
    mod_spectrum_k = 10.^aaa;
    power_spectrum = mod_spectrum_k .* k;
    
    [sigma_hh, sigma_hh_org] = modCuSpectrumJuanjiHh(sr, thetaEiLo, thetaEs, ...
                                phiEi, phiEs, ki, rms_mod_current, power_spectrum);
    
    scatter_angle_hh_result_diffpoint(j, 1)     = sigma_hh;
    scatter_angle_hh_result_diffpoint_org(j, 1) = sigma_hh_org;
end

diff_theta = thetaEi * 180/pi;
hh_result_backscatter_curr_0_wind_12     = scatter_angle_hh_result_diffpoint;
hh_result_backscatter_curr_0_wind_12_org = scatter_angle_hh_result_diffpoint_org;
save(fullfile(saveFolder, 'hh_result_backscatter_curr_0_wind_12.mat'), ...
     'diff_theta', 'hh_result_backscatter_curr_0_wind_12', 'hh_result_backscatter_curr_0_wind_12_org');

%% =========================================================================
%% 模块6：风速15m/s，无流
%% =========================================================================
close all;

inci_wave_freq = radar_freq;
lightspeed     = 3e8;
inci_wave_len  = lightspeed / inci_wave_freq;
ki             = 2*pi / inci_wave_len;

[PermittivityRel, PermittivityImg] = DebyeComplexPermittivity(inci_wave_freq);
sr = PermittivityRel - 1j*PermittivityImg;
ur = 1;

dphi = 0.01;
phi  = -pi : dphi : pi;
dk_s = 0.1;
k_s  = (0.4*ki) : dk_s : (10*ki);
[k_s, phi] = meshgrid(k_s, phi);

wsp0 = fopen('F:\6、董璐萌IEM\1、data\wind_current_folders_Opening_topic_2025-12-24\wind_15_curr_0\wsp\wsp0.bin', 'rb');
[log_wavenumber, log_spectrum_value] = read_bin_all(wsp0, 118, 0.016, 1);
[spectrum_num, ~] = size(log_spectrum_value);

scatter_angle_hh_result_diffpoint     = NaN(spectrum_num, 1);
scatter_angle_hh_result_diffpoint_org = NaN(spectrum_num, 1);

for j = 1:spectrum_num
    log_spectrum_value_onepoint = log_spectrum_value(j, :);
    
    valid_idx = isfinite(log_spectrum_value_onepoint);
    if sum(valid_idx) < 2
        warning('模块6 第%d个网格点有效谱数据不足，跳过。', j);
        continue;
    end
    
    modulation_wavespectrum = createFit2(log_wavenumber(valid_idx), ...
                                         log_spectrum_value_onepoint(valid_idx));
    
    log_k_s  = log10(k_s);
    aa       = modulation_wavespectrum(log_k_s);
    aa       = aa';
    [aaaa, bbbb] = size(k_s);
    aaa      = reshape(aa, aaaa, bbbb);
    mod_spectrum = 10.^aaa;
    
    sigma_c_pre = (k_s.*sin(phi)).^2 .* mod_spectrum .* k_s * dk_s .* dphi;
    sigma_c     = sqrt(sum(sigma_c_pre(:)));
    if sigma_c < 1e-4; sigma_c = 1e-4; end
    
    sigma_hight  = mod_spectrum .* k_s .* dk_s .* dphi;
    rms_surface  = sqrt(sum(sigma_hight(:)));
    rms_mod_current = rms_surface;
    
    slope_max  = 2 * sigma_c;
    slope_step = slope_max / 100;
    Zx = -0.2 : slope_step : slope_max;
    Zy = -slope_max : slope_step : slope_max;
    [Zx, Zy] = meshgrid(Zx, Zy);
    
    D0        = (1 + Zx.^2 + Zy.^2).^(-0.5);
    thetaEiLo = acos((cos(thetaEi) + Zx.*sin(thetaEi)) .* D0);
    
    kix = ki .* sin(thetaEiLo) .* cos(phiEi);
    kiy = ki .* sin(thetaEiLo) .* sin(phiEi);
    ksx = ki .* sin(thetaEs)   .* cos(phiEs);
    ksy = ki .* sin(thetaEs)   .* sin(phiEs);
    k5  = ksx - kix;
    k6  = ksy - kiy;
    k   = sqrt(k5.^2 + k6.^2);
    
    log_k          = log10(k);
    aa             = modulation_wavespectrum(log_k);
    aa             = aa';
    aaa            = reshape(aa, size(k));
    mod_spectrum_k = 10.^aaa;
    power_spectrum = mod_spectrum_k .* k;
    
    [sigma_hh, sigma_hh_org] = modCuSpectrumJuanjiHh(sr, thetaEiLo, thetaEs, ...
                                phiEi, phiEs, ki, rms_mod_current, power_spectrum);
    
    scatter_angle_hh_result_diffpoint(j, 1)     = sigma_hh;
    scatter_angle_hh_result_diffpoint_org(j, 1) = sigma_hh_org;
end

diff_theta = thetaEi * 180/pi;
hh_result_backscatter_curr_0_wind_15     = scatter_angle_hh_result_diffpoint;
hh_result_backscatter_curr_0_wind_15_org = scatter_angle_hh_result_diffpoint_org;
save(fullfile(saveFolder, 'hh_result_backscatter_curr_0_wind_15.mat'), ...
     'diff_theta', 'hh_result_backscatter_curr_0_wind_15', 'hh_result_backscatter_curr_0_wind_15_org');

%% =========================================================================
toc;