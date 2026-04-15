clear; clc;

% 设置数据文件夹路径
dataFolder = 'F:\6、董璐萌IEM\5、整理好的程序文件夹\2、单站流场调制后向尝试代码\第17版（angleThetaEsHhDiffWind.m）\计算结果\后向散射_不同风速_入射角40.00度_方位角0度\';
outputExcel = fullfile(dataFolder, '后向散射系数汇总.xlsx');

% 匹配文件名模式：hh_result_backscatter_curr_*_wind_*.mat
matFiles = dir(fullfile(dataFolder, 'hh_result_backscatter_curr_*_wind_*.mat'));
if isempty(matFiles)
    error('未找到任何匹配的 .mat 文件，请检查路径：%s', dataFolder);
end

% 存储所有数据，以便最后一次性写入（可选，也可以逐表写入）
for k = 1:length(matFiles)
    fileName = matFiles(k).name;
    filePath = fullfile(dataFolder, fileName);
    
    % 从文件名中解析风速（假设文件名包含 _wind_数字.mat）
    % 例如：hh_result_backscatter_curr_0_wind_3.mat
    tokens = regexp(fileName, 'wind_(\d+)\.mat', 'tokens');
    if isempty(tokens)
        warning('文件名 %s 不符合预期格式，跳过。', fileName);
        continue;
    end
    windSpeed = str2double(tokens{1}{1});
    % 如果风向信息不在文件名中，可以默认为0或从其他方式获取
    windDir = 0;   % 根据实际情况修改
    sheetName = sprintf('Wind_%d', windSpeed);
    
    % 加载 .mat 文件
    data = load(filePath);
    
    % 自动识别主要变量（后向散射系数）
    % 假设 .mat 文件中包含一个主要数据变量，以及可能的辅助变量如 diff_theta, phiEi_deg_list 等
    varNames = fieldnames(data);
    % 排除已知的辅助变量名（根据您的保存脚本调整）
    auxVars = {'diff_theta', 'phiEi_deg_list', 'thetaEi_deg'};
    mainVar = '';
    for i = 1:length(varNames)
        if ~ismember(varNames{i}, auxVars)
            mainVar = varNames{i};
            break;
        end
    end
    if isempty(mainVar)
        warning('文件 %s 中未找到主要数据变量，跳过。', fileName);
        continue;
    end
    
    sigma_hh = data.(mainVar);   % 后向散射系数，单位 dB（根据您的代码）
    % 如果数据是复数或线性值，请根据实际情况处理
    if isreal(sigma_hh)
        % 假设已经是 dB 值
        sigma_hh_dB = sigma_hh;
    else
        sigma_hh_dB = 10*log10(abs(sigma_hh));
    end
    
    % 读取入射角（如果存在）
    if isfield(data, 'diff_theta')
        diff_theta = data.diff_theta;
    elseif isfield(data, 'thetaEi_deg')
        diff_theta = data.thetaEi_deg;
    else
        diff_theta = NaN;
    end
    
    % 创建表格：包含网格点序号、dB值、线性值（可选）
    nPoints = length(sigma_hh_dB);
    % 如果您还需要线性值，可以从 dB 转换回来（假设 sigma_hh_dB 是 dB）
    sigma_hh_lin = 10.^(sigma_hh_dB / 10);
    
    T = table((1:nPoints)', sigma_hh_dB, sigma_hh_lin, ...
        'VariableNames', {'网格点序号', '后向散射系数_dB', '后向散射系数_线性'});
    
    % 添加入射角信息作为表格属性（可选）
    if ~isnan(diff_theta)
        T.Properties.VariableDescriptions{2} = sprintf('入射角 = %.2f°', diff_theta);
    end
    
    % 写入 Excel 文件
    if k == 1
        writetable(T, outputExcel, 'Sheet', sheetName, 'WriteMode', 'replacefile');
    else
        writetable(T, outputExcel, 'Sheet', sheetName, 'WriteMode', 'Append');
    end
    
    fprintf('已写入风速 %d m/s（风向 %d°）的数据，共 %d 个网格点。\n', windSpeed, windDir, nPoints);
end

fprintf('\n所有数据已导出到：%s\n', outputExcel);