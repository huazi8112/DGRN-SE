function bar_figure(dataset)

C1 = [0.890196078431373	0.101960784313725	0.109803921568627];
C2 = [0.117647058823529	0.564705882352941	1];

C3 = [0.4667, 0.6745, 0.1882];   % 第3组 – 绿色（示例，你可替换成任意 RGB）

figureUnits = 'centimeters';
figureWidth = 16;
figureHeight = 8;

%% Histogram drawing
figureHandle = figure;
set(gcf, 'Units', figureUnits, 'Position', [0 0 figureWidth figureHeight]); % define the new figure dimensions
hold on

GO = bar(dataset,1,'EdgeColor','k');

GO(1).FaceColor = C1;
GO(2).FaceColor = C2;
GO(3).FaceColor = C3;


set(gca, 'Box', 'off', ...                                         
         'XGrid', 'off', 'YGrid', 'on', ...                        
         'TickDir', 'out', 'TickLength', [.01 .01], ...            
         'XMinorTick', 'off', 'YMinorTick', 'off', ...             
         'XColor', [.1 .1 .1],  'YColor', [.1 .1 .1])       

hYLabel = ylabel('CH value');
hLegend = legend([GO(1),GO(2),GO(3)], ...
                 'Dataset 1', 'Dataset 2', 'Dataset 3',...
                 'Location', 'northwest');
set(gca, 'FontName', 'Helvetica', 'FontSize', 9)
set([hYLabel,hLegend], 'FontName',  'Helvetica')
set([hYLabel,hLegend], 'FontSize', 10)

set(gca,'Color',[1 1 1])
set(gcf,'Color','w')
figW = figureWidth;
figH = figureHeight;
set(figureHandle,'PaperUnits',figureUnits);
set(figureHandle,'PaperPosition',[0 0 figW figH]);
fileout = 'CH index';
print(figureHandle,[fileout,'.png'],'-r600','-dpng');