clear,clc
% load del-final_result1_wavelet-500-(0.45)-hESC-merge-327.mat
load final_result1_wavelet-(0.035)-GM-merge.mat
data = new_Rectime;
% label = new_name;

ylbs={'FCGR2B';'PCLAF';'F630028O10RIK'}
data = mapminmax(data,0,1);

X = 1:size(data,2);
Z = data';

map = [0.164705882352941	0.211764705882353	0.231372549019608
0.00392156862745098	0.596078431372549	0.458823529411765
0.600000000000000	0.721568627450980	0.596078431372549
0.996078431372549	0.807843137254902	0.658823529411765
1	0.517647058823530	0.486274509803922
0.909803921568627	0.290196078431373	0.372549019607843
0.752941176470588	0.223529411764706	0.168627450980392
0.588235294117647	0.156862745098039	0.105882352941176];

figureUnits = 'centimeters';
figureWidth = 16;
figureHeight = 10;

figureHandle = figure;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]);

%% Three-dimensional filled line chart drawing
p = FilledPlot3(X,Z,map,1,0.8);
hXLabel = xlabel('t');
hYLabel = ylabel('Gene');
hZLabel = zlabel('Normalized TPM');

set(gca, 'Box', 'on', ...                                
         'LineWidth',1,...                                
         'XGrid', 'on', 'YGrid', 'on', 'ZGrid', 'on',...  
         'TickDir', 'out', 'TickLength', [.015 .015], ... 
         'XMinorTick', 'off', 'YMinorTick', 'off', ...    
         'XColor', [.1 .1 .1],  'YColor', [.1 .1 .1],...  %%%%%%%%%%%%%%更改
         'ytick',0:7,...
         'yticklabels',ylbs,...
         'xlim',[1 size(data,2)],'zlim',[0 1.2])

set(gca, 'FontName', 'Arial', 'FontSize', 10)
set([hXLabel, hYLabel,hZLabel], 'FontSize', 11, 'FontName', 'Arial')

set(gcf,'Color',[1 1 1])
figW = figureWidth;
figH = figureHeight;
set(figureHandle,'PaperUnits',figureUnits);
set(figureHandle,'PaperPosition',[0 0 figW figH]);
fileout = 'TPM';
view(310,30)
print(figureHandle,[fileout,'.png'],'-r600','-dpng');


% 在导出前添加这行代码
set(gcf, 'Renderer', 'painters');

% 然后导出
print(figureHandle, [fileout, '.eps'], '-depsc2', '-tiff', '-r600', '-painters');
