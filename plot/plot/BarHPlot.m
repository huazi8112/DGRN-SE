function BarHPlot(x,y,label,fileout)

% C = [0.638190045248869	0.0239517345399698	0.262745098039216
% 0.871855203619910	0.296651583710407	0.294117647058824
% 0.972549019607843	0.557948717948718	0.321568627450980
% 0.992156862745098	0.817496229260935	0.492006033182504
% 0.996078431372549	0.985761689291101	0.726938159879336
% 0.902865761689292	0.960784313725490	0.601809954751131
% 0.622865761689291	0.848144796380091	0.643137254901961
% 0.322714932126696	0.675656108597285	0.679819004524887
% 0.293695324283560	0.401870286576169	0.677405731523379];

% 扩展原始颜色方案
original_C = [0.6382 0.0240 0.2627
             0.8719 0.2967 0.2941
             0.9725 0.5579 0.3216
             0.9922 0.8175 0.4920
             0.9961 0.9858 0.7269
             0.9029 0.9608 0.6018
             0.6229 0.8481 0.6431
             0.3227 0.6757 0.6798
             0.2937 0.4019 0.6774];
num_colors = length(y);
C = interp1(linspace(1,num_colors,9), original_C, 1:num_colors);

figureUnits = 'centimeters';
figureWidth = 16;
figureHeight = 10;

figureHandle = figure;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]); % define the new figure dimensions
hold on

%% Draw a horizontal single group multicolor histogram
GO = barh(y,x,0.8,'EdgeColor','k');
ylim([1 length(y)])
hXLabel = xlabel('Average p-value');
hYLabel = ylabel('Gene combination');
ylim([1 length(y)])
GO.FaceColor = 'flat';
yticks(1:length(y))
yticklabels(label)
for i = 1:length(y)
    GO.CData(i,:) = C(i,:);
end

set(gca, 'Box', 'off', ...                                         
         'XGrid', 'off', 'YGrid', 'off', ...                       
         'TickDir', 'out',...
         'XMinorTick', 'off', 'YMinorTick', 'off', ...             
         'XColor', [.1 .1 .1],  'YColor', [.1 .1 .1]) 

%显示每个柱子上标注
 xtips=GO(1).XEndPoints;
 ytips=GO(1).YEndPoints;
 labels=string(GO(1).YData);
 text(ytips,xtips,labels,'HorizontalAlignment','left')

set(gca, 'FontName', 'Arial', 'FontSize', 10)
set([hXLabel,hYLabel], 'FontName',  'Arial', 'FontSize', 10)

set(gcf,'Color',[1 1 1])

figW = figureWidth;
figH = figureHeight;
set(figureHandle,'PaperUnits',figureUnits);
set(figureHandle,'PaperPosition',[0 0 figW figH]);
print(figureHandle,[fileout,'.png'],'-r600','-dpng');


