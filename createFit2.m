% 使用线性插值方法对频谱数据的对数坐标进行非参数化拟合，适合在不需要数学模型的情况下直接根据数据点进行平滑插值。
function [fitresult, gof] = createFit2(log_wavenumber, log_spectrum_value18)
%CREATEFIT2(LOG_WAVENUMBER,LOG_SPECTRUM_VALUE18)
%  Create a fit.
%
%  Data for 'untitled fit 1' fit:
%      X Input : log_wavenumber
%      Y Output: log_spectrum_value18
%  Output:
%      fitresult : a fit object representing the fit.
%      gof : structure with goodness-of fit info.
%
%  另请参阅 FIT, CFIT, SFIT.

%  由 MATLAB 于 07-Jul-2022 12:26:17 自动生成


%% Fit: 'untitled fit 1'.
[xData, yData] = prepareCurveData( log_wavenumber, log_spectrum_value18 );

% Set up fittype and options.
ft = 'linearinterp';

% Fit model to data.
[fitresult, gof] = fit( xData, yData, ft, 'Normalize', 'on' );

% Plot fit with data.
% figure( 'Name', 'untitled fit 1' );
% h = plot( fitresult, xData, yData );
% legend( h, 'log_spectrum_value18 vs. log_wavenumber', 'untitled fit 1', 'Location', 'NorthEast', 'Interpreter', 'none' );
% % Label axes
% xlabel( 'log_wavenumber', 'Interpreter', 'none' );
% ylabel( 'log_spectrum_value18', 'Interpreter', 'none' );
% grid on


