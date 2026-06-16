% demo 1
dataMat=[5 0 0 0 0 0 0 0;
    0 4 2 0 0 0 0 0;
    0 0 3 0 0 0 0 0;
    0 0 0 2 0 0 0 0;
    0 0 0 0 4 0 0 0;
    0 0 0 0 0 3 0 0;
    0 0 0 0 0 0 4 0;
    0 0 0 0 0 0 0 1;
       ];
 colName = {'ANXA3', 'CYP1B1', 'CEP85L', 'HAS2', 'PHF17', 'Rhox5', 'Dab2', 'Gm28439'};
 rowName = {'TNBC', 'ER+BC', 'POAG', 'LC', 'OA', 'ccRCC', 'MI', 'FSGS', 'NTD'};

CC=chordChart(dataMat,'rowName',rowName,'colName',colName);
CC=CC.draw();
% CC.setChordColorByMap([0,0,.8;.8,0,0])
CC.setFont('FontSize',17,'FontName','Cambria')
CC.tickState('on')
