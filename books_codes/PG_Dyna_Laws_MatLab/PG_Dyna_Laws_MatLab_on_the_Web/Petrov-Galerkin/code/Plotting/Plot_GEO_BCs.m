
% Plot Geometry and boundaries

plot3(GEO.XP(1,:),GEO.XP(3,:),GEO.XP(2,:),'ko')
hold on
plot3(GEO.XP(1,GEO.BC_list{2}{1}),GEO.XP(3,GEO.BC_list{2}{1}),GEO.XP(2,GEO.BC_list{2}{1}),'ro')
plot3(GEO.XP(1,:),GEO.XP(3,:),GEO.XP(2,:),'ko')
hold on
plot3(GEO.XP(1,GEO.BC_list{3}{1}),GEO.XP(3,GEO.BC_list{3}{1}),GEO.XP(2,GEO.BC_list{3}{1}),'ro')
hold on
plot3(GEO.XP(1,GEO.BC_list{4}{1}),GEO.XP(3,GEO.BC_list{4}{1}),GEO.XP(2,GEO.BC_list{4}{1}),'ro')
hold on
plot3(GEO.XP(1,GEO.BC_list{6}{1}),GEO.XP(3,GEO.BC_list{6}{1}),GEO.XP(2,GEO.BC_list{6}{1}),'ro')
hold on
plot3(GEO.XP(1,POS),GEO.XP(3,POS),GEO.XP(2,POS),'co')