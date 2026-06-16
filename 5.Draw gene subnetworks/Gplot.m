C = [0.141176470588235	0	0.847058823529412
    0.113725490196078	0.180392156862745	0.976470588235294
    0.207843137254902	0.458823529411765	1
    0.329411764705882	0.678431372549020	1
    0.490196078431373	0.847058823529412	1
    0.674509803921569	0.949019607843137	1
    0.890196078431373	0.996078431372549	1
    1	0.992156862745098	0.890196078431373
    1	0.898039215686275	0.674509803921569
    1	0.713725490196078	0.490196078431373
    1	0.450980392156863	0.329411764705882
    0.988235294117647	0.207843137254902	0.227450980392157
    0.886274509803922	0.105882352941176	0.192156862745098
    0.647058823529412	0	0.129411764705882];

%% Subnets1
new_maprho = [0 1 0 0 1
              1 0 1 0 0
              0 1 0 1 0
              0 0 1 0 1
              1 0 0 1 0];

names={'ANXA3' 'CYP1B1' 'CEP85L' 'HAS2' 'PHF17'};
h = setHandel(10,8);
set(gcf,'color','w')
G=graph(new_maprho,'Upper');  
pG= plot(G,'Layout','auto','Marker','o','NodeLabel',names,'LineWidth',3,...
    'MarkerSize',15,'NodeColor',C(13,:));
pG.EdgeColor=C(10,:);
PG.NodeFontName='Cambria';
pG.NodeFontSize=12;
pG.NodeLabelColor='k';
set(gca,'Visible','off')
outpng(h,10,8,'Subnets1')

%% geneconb1
new_maprho = [0 1 0 0 1
              1 0 1 0 0
              0 1 0 1 0
              0 0 1 0 1
              1 0 0 1 0];


names={'ANXA3' 'CYP1B1' 'CEP85L' 'HAS2' 'PHF17'};
h = figure;
subplot(1,6,1);
set(gcf,'color','w')
G=graph(new_maprho,'Upper'); 
pG= plot(G,'Layout','auto','Marker','o','NodeLabel',names,'LineWidth',3,...
    'MarkerSize',15,'NodeColor',C(13,:));
pG.EdgeColor=C(10,:);
PG.NodeFontName='Cambria';
pG.NodeFontSize=12;
pG.NodeLabelColor='k';
set(gca,'Visible','off')

savefig(gcf, 'geneconb-hESC.fig');


subplot(1,6,2)
new_maprho = [0 1 0 0
              1 0 1 0
              0 1 0 1
              0 0 1 0];

G=graph(new_maprho,'Upper');  
pG= plot(G,'Layout','auto','Marker','o','NodeLabel',names([1,2,3,4]),'LineWidth',3,...
    'MarkerSize',15,'NodeColor',C(13,:));
pG.EdgeColor=C(10,:);
PG.NodeFontName='TimesNewRoman';
pG.NodeFontSize=12;
pG.NodeLabelColor='k';
set(gca,'Visible','off')

subplot(1,6,3)
new_maprho =[0 1 0 0
              1 0 1 0
              0 1 0 1
              0 0 1 0];
G=graph(new_maprho,'Upper');  
pG= plot(G,'Layout','auto','Marker','o','NodeLabel',names([1,2,3,5]),'LineWidth',3,...
    'MarkerSize',15,'NodeColor',C(13,:));
pG.EdgeColor=C(10,:);
PG.NodeFontName='TimesNewRoman';
pG.NodeFontSize=12;
pG.NodeLabelColor='k';
set(gca,'Visible','off')

subplot(1,6,4)
new_maprho =[0 1 0 0
              1 0 1 0
              0 1 0 1
              0 0 1 0];
G=graph(new_maprho,'Upper');  
pG= plot(G,'Layout','auto','Marker','o','NodeLabel',names([1,2,4,5]),'LineWidth',3,...
    'MarkerSize',15,'NodeColor',C(13,:));
pG.EdgeColor=C(10,:);
PG.NodeFontName='TimesNewRoman';
pG.NodeFontSize=12;
pG.NodeLabelColor='k';
set(gca,'Visible','off')


subplot(1,6,5)
new_maprho =[0 1 0 0
              1 0 1 0
              0 1 0 1
              0 0 1 0];
G=graph(new_maprho,'Upper');  
pG= plot(G,'Layout','auto','Marker','o','NodeLabel',names([1,3,4,5]),'LineWidth',3,...
    'MarkerSize',15,'NodeColor',C(13,:));
pG.EdgeColor=C(10,:);
PG.NodeFontName='TimesNewRoman';
pG.NodeFontSize=12;
pG.NodeLabelColor='k';
set(gca,'Visible','off')

subplot(1,6,6)
new_maprho = [0 1 0 0
              1 0 1 0
              0 1 0 1
              0 0 1 0];
G=graph(new_maprho,'Upper'); 
pG= plot(G,'Layout','auto','Marker','o','NodeLabel',names([2,3,4,5]),'LineWidth',3,...
    'MarkerSize',15,'NodeColor',C(13,:));
pG.EdgeColor=C(10,:);
PG.NodeFontName='TimesNewRoman';
pG.NodeFontSize=12;
pG.NodeLabelColor='k';
set(gca,'Visible','off')

% outpng(h,25,5,'geneconb1')
savefig(gcf, 'geneconb1-hESC.fig');
