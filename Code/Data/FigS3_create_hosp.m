
% analyze data availability for hospitalizations
close all
clear all
col2=rgb('Red');
col3=rgb('Black');
col4=rgb('RoyalBlue');
colg=rgb('ForestGreen');
coln2=rgb('DarkMagenta');
load Data/hos                % load weekly new hospitalizations, Dataset 1 
num_weeks = size(unique(hos.week),1);
num_cat   = 11; 
age=  sort(unique(hos.age));
num_age = size(age,1);
count_age = zeros(num_age,1);
for c=1:num_age
    count_age(c) = size(find(hos.age==age(c)),1)/num_weeks;
end
ix=[5;13;8;10;11;12;15;17;19;21;23];
age_model = age(ix,1); x1 = categorical(age_model); x1=reordercats(x1,cellstr(x1)') ; y1 = count_age(ix,1);
ix2 = setdiff((1:1:num_age)',ix);
age_non   = age(ix2,1); x2 = categorical(age_non);  y2 = count_age(ix2,1);
figure(1)
box on
ax = gca;
ax.LineWidth = 2;
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
bar(x1,y1,'r'); hold on; bar(x2,y2,'b');
title('Perc. weeks available hospitalizations CoviChron data, by age only')
set(gca,'fontsize',40);
hold off;
% plot publicly available hospitalization data from Dashboard + PNAS Nexus, obtained in
% load_data, against CoviChron data (from CBS + DHD)
load Data/hos2w
dates1 = unique(hos.week);
dates2 = hos2w.Var1;
hos_chron = NaN(num_weeks,10);
for i=1:length(dates1)
    for j=1:size(ix,1)
        ix_n=find(hos.age==age_model(j) & hos.week==dates1(i));
        if isempty(ix_n)==0
       hos_chron(i,j) = hos.total(ix_n);
        end
    end
end
 exportgraphics(gcf,'fig1.png');
% sum across the first two ages to match hos1
hos_chron=[sum(hos_chron(:,1:2),2) hos_chron(:,3:end)];
% fill in ages 0-10, 10-20
for i=1:length(dates1)
        ix_n = find(hos.age==age(1) & hos.week==dates1(i));
    if isempty(ix_n)==0
    hos_chron(i,1) = hos.total(ix_n);
    end
 end




% plot differences in datasets
num_age = 10;
xtitle = ["[0-10)";age_model(3:end-1);"90+"];

figure(2)

set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);

for i=1:num_age
subplot(5,2,i)
hold on
box on
ax = gca;
ax.LineWidth = 2;
plot(dates1,hos_chron(:,i),'.','MarkerSize',20,'color',col4);hold on
plot(dates2,hos2w.hos_week(:,i),'.','MarkerSize',20,'color',col3);
title(xtitle(i));
set(gca,'fontsize',20);
end
lgd=legend('CBS', 'RIVM','Location', 'northeast')
set(lgd,...
    'Position',[0.473389356681446 0.475923566858158 0.0582983183885823 0.0710621032659614]);
%sgtitle('Weekly Hospitalizations','FontSize',30)
hold off;
% exportgraphics(gcf,'fig2.png');

 % fill in missing observations for first dataset
 hos1 = [hos2w.hos_week(1,:);hos_chron];
  for i=1:num_weeks
     for j=1:10
         if isnan(hos1(i+1,j))==1
             hos1(i+1,j) = hos2w.hos_week(i+1,j);
         elseif hos1(i+1,j)==0
            hos1(i+1,j) = hos2w.hos_week(i+1,j);
         end
     end
 end
% replace last 3 observations with dashboard data, as the chron data is not
% reliable
hos1(end-2:end,:) =  hos2w.hos_week(end-2:end,:);
% plot new data
figure(3)

set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);

for i=1:num_age
subplot(5,2,i)
hold on
box on
ax = gca;
ax.LineWidth = 2;
plot(dates2,hos1(:,i),'.','MarkerSize',20,'color',col4);
title(xtitle(i));
set(gca,'fontsize',20);
end
legend('Covichron Hosp', 'RIVM Data Hosp','Location', 'northeast')
sgtitle('Weekly Hospitalizations','FontSize',30)
hold off;
% exportgraphics(gcf,'fig3.png');
% construct data, sum of medium and high risk, and low risk in the same age
% categories, but medium and high only if low is not available since we
% will use their sum
% plot data availability by age and risk
age=  sort(unique(hos.age));
num_age = size(age,1);
count_age = zeros(num_age,3);
for c=1:num_age
    count_age(c,1) = size(find(hos.age==age(c)& hos.high>0 & hos.highmed==0),1)/num_weeks;
    count_age(c,2) = size(find(hos.age==age(c)& hos.low>0),1)/num_weeks;
    count_age(c,3) = size(find(hos.age==age(c)& hos.highmed==1),1)/num_weeks;
end
ix=[5;13;8;10;11;12;15;17;19;21;23];
age_model = age(ix,1); x1 = categorical(age_model); x1=reordercats(x1,cellstr(x1)') ; y1 = count_age(ix,:);
ix2 = setdiff((1:1:num_age)',ix);
age_non   = age(ix2,1); x2 = categorical(age_non);  y2 = count_age(ix2,:);
names = ["High risk","Low risk","High and medium risk"];
col1=rgb('RoyalBlue');
col2=rgb('DarkMagenta');
col3=rgb('Green');
col4 = rgb("DeepSkyBlue");
col5=rgb("Orchid");
col6=rgb('DarkOrange');
col7=rgb('DeepSkyBlue');
coln=cat(3,col7,col6);
x3=x1;
x3(11,1)="90+";
figure(4)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
    ax = gca;
   
for i=2:3
    subplot(2,1,i-1)
    bar(x3,y1(:,i),'FaceColor',coln(:,:,i-1)); hold on; 
    ylim([0,1])
    %bar(x2,y2(:,i),'b');
    set(gca,'fontsize',20);
    title(names(i));
end
sgtitle('Perc. weeks available by age and risk, CoviChron data','FontSize',30);
hold off;
exportgraphics(gcf,'fig4.png');
hos2 = NaN(num_weeks,11,3); % high and medium, low and total (total only if one of low and high medium not available, else we use data twice
ix1=[5;13;8;10;11;12;15;17;19;21;23];
for i=1:num_weeks
    for j=1:size(ix1,1)
        ix_n=find(hos.age==age_model(j) & hos.highmed==1 & hos.week==dates1(i));
        if isempty(ix_n)==0
        if isnan(hos.medium(ix_n))
            hos2(i,j,1) = hos.high(ix_n);
        else
            hos2(i,j,1) = hos.high(ix_n)+ hos.medium(ix_n);
        end
        end
        ix_n = find(hos.age==age_model(j) & hos.low>0 & hos.week==dates1(i));
                if isempty(ix_n)==0
        hos2(i,j,2) = hos.low(ix_n);
                end
        ix_n = find((hos.age==age_model(j) & isnan(hos.low)+isnan(hos.high))>0  & hos.week==dates1(i));
                if isempty(ix_n)==0
        hos2(i,j,3) = hos.total(ix_n);
                end
    end
end
% aggregate into ages 0-40, 40-60, 60-80, 80+ the high plus medium risk
hos2(find(isnan(hos2)))=0;
hos2a =cat(2,sum(hos2(:,1:5,1),2), sum(hos2(:,6:7,1),2), sum(hos2(:,8:9,1),2),sum(hos2(:,10:11,1),2));
for i=1:num_weeks
    ix_n=find(hos.age==age(22) & hos.week==dates1(i));
    if isempty(ix_n)==0 & hos2a(i,4)==0
            if isnan(hos.medium(ix_n))
            hos2a(i,4) = hos.high(ix_n);
            else
            hos2a(i,4) = hos.high(ix_n)+ hos.medium(ix_n);
            end
    end
end
hos2a(find(hos2a==0))=NaN;
% aggregate into ages 0-40, 40-60, 60-80, 80+ 
hos2b =cat(2,sum(hos2(:,1:5,2),2), sum(hos2(:,6:7,2),2), sum(hos2(:,8:9,2),2),sum(hos2(:,10:11,2),2));
for i=1:num_weeks
    ix_n=find(hos.age==age(22) & hos.week==dates1(i));
    if isempty(ix_n)==0 & hos2b(i,4)==0
            hos2b(i,4) = hos.low(ix_n);
    end
end
hos2b(find(hos2b==0))=NaN;
% find the indexes where both high/med and low are available, and delete an
% observation from low to make sure the same data is not used twice
ix = zeros(size(hos2a));
for i=1:num_weeks
    for j=1:4
        ix(i,j) = hos2a(i,j)>0 & hos2b(i,j)>0;
    end
end
 for i=1:num_weeks
    for j=1:4
        if ix(i,j)==1
            hos2b(i,j)=NaN;
        end
    end
 end
 % suggests that low should not be used, or the sum should not be used; not
 % using low
 hos2 = [NaN(1,4); hos2a(1:94,:); NaN(2,4)]; % replace the last two observations with not available as they are not reliable
save("hos2.mat","hos2"); 
 save("hos1.mat","hos1"); 

