addpath(genpath(pwd))
close all;
load Data/pop                % load population 
pop0=pop;
load Data/hos1                % load weekly new hospitalizations, Dataset 1: by age, all risk, age categories: 0-10,10-20,,...,80-90,90+ 
load Data/hos2                % load weekly new hospitalizations, Dataset 2: medium plus high 
hos1 = hos1(2:end,:);
hos2 = hos2(2:end,:);
load Output/x_e;
x_post=x_e;
load Output/x_post_week      % load posteriors weekly new hospitalizations by age and risk
load Output/x_post_week_inf  % load posteriors weekly new hospitalizations by age and risk
% initializations
num_arisk =4;
num_times=size(hos1,1);
num_cat=11;
num_ens=size(x_e,2);
num_risk=3;
inf = zeros(num_cat,num_ens,num_times,6); % infections, 1 high 2 med 3 low 
% x_post_week_inf = x_post_week_inf1;
% x_post_week = x_post_week_hos1;
for t=1:num_times
    for c=1:num_cat
                       inf(c,:,t,1)=sum(x_post_week_inf((c-1)*num_risk*2+(1:1:2)',:,t),1)/pop0(c,1);
                       inf(c,:,t,2)=sum(x_post_week_inf((c-1)*num_risk*2+(3:1:4)',:,t),1)/pop0(c,2);
                       inf(c,:,t,3)=sum(x_post_week_inf((c-1)*num_risk*2+(5:1:6)',:,t),1)/pop0(c,3);      
                       inf(c,:,t,4)=sum(x_post_week_inf((c-1)*num_risk*2+2,:,t),1)/pop0(c,1);
                       inf(c,:,t,5)=sum(x_post_week_inf((c-1)*num_risk*2+4,:,t),1)/pop0(c,2);
                       inf(c,:,t,6)=sum(x_post_week_inf((c-1)*num_risk*2+6,:,t),1)/pop0(c,3);      
    end
end

% plot estimates 
col1 = zeros(3,3);
col2 = zeros(3,3);
col2(2,:)=rgb('DarkOrange');
col2(3,:)=rgb('DeepSkyBlue');
col2(1,:)=rgb('MediumOrchid');
col1(2,:)=rgb('Orange');
col1(3,:)=rgb('LightSkyBlue');
col1(1,:)=rgb('Orchid');

% calculate infections per population 
data1=readtable('dates.xlsx','ReadVariableNames',1); % import dates
date1 = datetime(data1.week, 'InputFormat', 'MM-dd-yyyy');
xtitle = ["[0-5)";"[5,10)";"[10,20)";"[20,30)";"[30,40)";"[40-50)";"[50,60)";"[60,70)";"[70,80)";"[80,90)";"90+"];
tot_inf=squeeze(sum(inf,3));
ratio=zeros(num_risk,num_cat,3);
for c=1:num_cat
    for i=1:2*num_risk
    ratio(i,c,1)=shiftdim(mean(tot_inf(c,:,i),2));
    ratio(i,c,2)=shiftdim(quantile(tot_inf(c,:,i),0.025,2));
    ratio(i,c,3)=shiftdim(quantile(tot_inf(c,:,i),0.975,2));
    end
end
xbar = (1:1:num_risk*num_cat)';
ybar=zeros(num_cat*num_risk,3);
ybar2=zeros(num_cat*num_risk,3);
for j=1:3
ybar(:,j)=reshape((ratio(1:num_risk,:,j)),[num_cat*num_risk 1]);
ybar2(:,j)=reshape((ratio(num_risk+1:end,:,j)),[num_cat*num_risk 1]);
end

new_colors=repmat(col1,num_cat,1);
new_colors2=repmat(col2,num_cat,1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1: plot cumulative infections by age and risk, bar charts
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fig1=figure(1);
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
set(gca,'fontsize',40);
b=bar(xbar,ybar(:,1));
b.FaceColor='flat';
for j = 1:length(xbar)
    b.CData(j,:) = new_colors(j,:);
end
hold on;
b2=bar(xbar,ybar2(:,1));
b2.FaceColor='flat';
for j = 1:length(xbar)
    b2.CData(j,:) = new_colors2(j,:);
end
ylabel({'Inf. to pop. ratio in each age-risk group'});set(gca,'Fontsize',30);

for j=1:1:length(xbar)
    aline(j)=line([xbar(j) xbar(j)],[ybar(j,2) ybar(j,3)],'Color',new_colors(j,:),'LineWidth',7);hold on;
          uistack(aline(j),'top');
     aline2(j)=line([xbar(j) xbar(j)],[ybar2(j,2) ybar2(j,3)],'Color',new_colors2(j,:),'LineWidth',7);hold on;
          uistack(aline2(j),'top');
end

hold off;
for j=1:1:length(xbar)
   line([xbar(j) xbar(j)],[ybar(j,2) ybar(j,3)],'Color','k','LineWidth',1);hold on;
   line([xbar(j) xbar(j)],[ybar2(j,2) ybar2(j,3)],'Color','k','LineWidth',1);hold on;
end
name_RU={'Breakthrough and re-infections high risk' 'Total infections high risk','Breakthrough and re-infections medium risk','Total infections medium risk','Breakthrough and re-infections low risk','Total infections low risk'};
lgd=legend([aline2(1) aline(1) aline2(2) aline(2) aline2(3) aline(3)],name_RU);
set(lgd,...
    'Position',[0.455187063148834 0.704768511683604 0.295312491990626 0.212357210902534],...
    'FontSize',20);

hold on
%sgtitle('Infections by age and risk group 2020-2021','FontSize',40);    
lgd.FontSize = 20;  
       ax = gca;
xticks(xbar(2:3:end));
xticklabels(xtitle) 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Added in plot_burden2.m: round 6 serosurvey estimates on Figure 1
% inf_among_all_round6 -> dots (with 95% CI) centred on the bars
% (inf_among_vax_round6 is not plotted)
% Risk "Yes" -> high and medium bars; "No" -> low bar; "all" -> all three bars
% Age group "a-b" -> every model age category that overlaps [a, b]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
S_all = load('Data/inf_among_all_round6.mat');
T = S_all.inf_among_all_round6;
age_low = [0 5 10 20 30 40 50 60 70 80 90];   % lower bounds of the 11 model age categories
x_shift = 0;                                    % dots centred on the bars
    age_r6  = strtrim(string(T{:,1}));
    risk_r6 = lower(strtrim(string(T{:,2})));
    est_r6  = T.Seroprevalence_cor/100;
    lo_r6   = T.LowerCL_cor/100;
    up_r6   = T.UpperCL_cor/100;
    xs=[]; ys=[]; ls=[]; us=[];
    for i = 1:height(T)
        tok = regexp(age_r6(i),'(\d+)\s*[-–]\s*(\d+)','tokens','once');
        if isempty(tok) || isnan(est_r6(i)); continue; end
        a = str2double(tok{1}); bnd = str2double(tok{2});
        cats = find(age_low <= bnd & [age_low(2:end) 200] > a);
        switch risk_r6(i)
            case "yes";  rr = [1 2];
            case "no";   rr = 3;
            case "all";  rr = [1 2 3];
            otherwise;   continue;
        end
        for c = cats
            for r = rr
                xs(end+1) = (c-1)*num_risk + r + x_shift; %#ok<SAGROW>
                ys(end+1) = est_r6(i); ls(end+1) = lo_r6(i); us(end+1) = up_r6(i); %#ok<SAGROW>
            end
        end
    end
    hold on;
    h_r6 = errorbar(xs, ys, ys-ls, us-ys, 'o', 'Color','k', 'MarkerFaceColor','k', ...
        'MarkerEdgeColor','k', 'MarkerSize',10, 'LineWidth',1.5, 'CapSize',6, 'LineStyle','none');
lgd=legend([aline2(1) aline(1) aline2(2) aline(2) aline2(3) aline(3) h_r6], ...
    [name_RU, {'Survey round 6: infected among all'}]);
set(lgd,'Position',[0.455187063148834 0.68 0.295312491990626 0.24],'FontSize',20);
hold off;

% calculate hospitalizations per infection
inf = zeros(num_cat,num_ens,num_times,3); % infections, 1 high 2 med 3 low 
for t=1:num_times
    for c=1:num_cat
                        inf(c,:,t,1)=sum(x_post_week_inf((c-1)*num_risk*2+(1:1:2)',:,t),1);
                        inf(c,:,t,2)=sum(x_post_week_inf((c-1)*num_risk*2+(3:1:4)',:,t),1);
                        inf(c,:,t,3)=sum(x_post_week_inf((c-1)*num_risk*2+(5:1:6)',:,t),1);
    end
end
tot_inf=squeeze(sum(inf,3));

hosp = zeros(num_cat-4,num_ens,2*num_risk); % infections, 1 high 2 med 3 low 
for c=1:num_cat-4
    if c==1
                        hosp(c,:,1)=(sum(x_post_week((c-1)*num_risk*2+(1:1:2)',:,:),[1 3])+sum(x_post_week(c*num_risk*2+(1:1:2)',:,:),[1 3])...
                            +sum(x_post_week((c+1)*num_risk*2+(1:1:2)',:,:),[1 3])+sum(x_post_week((c+2)*num_risk*2+(1:1:2)',:,:),[1 3])+...
                            sum(x_post_week((c+3)*num_risk*2+(1:1:2)',:,:),[1 3]))./sum(tot_inf(1:5,:,1),1);
                        hosp(c,:,2)=(sum(x_post_week((c-1)*num_risk*2+(3:1:4)',:,:),[1 3])+sum(x_post_week(c*num_risk*2+(3:1:4)',:,:),[1 3])...
                            +sum(x_post_week((c+1)*num_risk*2+(3:1:4)',:,:),[1 3])+sum(x_post_week((c+2)*num_risk*2+(3:1:4)',:,:),[1 3])+...
                            sum(x_post_week((c+3)*num_risk*2+(3:1:4)',:,:),[1 3]))./sum(tot_inf(1:5,:,2),1);
                       hosp(c,:,3)=(sum(x_post_week((c-1)*num_risk*2+(5:1:6)',:,:),[1 3])+sum(x_post_week(c*num_risk*2+(5:1:6)',:,:),[1 3])...
                            +sum(x_post_week((c+1)*num_risk*2+(5:1:6)',:,:),[1 3])+sum(x_post_week((c+2)*num_risk*2+(5:1:6)',:,:),[1 3])+...
                            sum(x_post_week((c+3)*num_risk*2+(5:1:6)',:,:),[1 3]))./sum(tot_inf(1:5,:,3),1);
                       hosp(c,:,4)=(sum(x_post_week((c-1)*num_risk*2+2,:,:),[1 3])+sum(x_post_week(c*num_risk*2+2,:,:),[1 3])...
                            +sum(x_post_week((c+1)*num_risk*2+2,:,:),[1 3])+sum(x_post_week((c+2)*num_risk*2+2,:,:),[1 3])+...
                            sum(x_post_week((c+3)*num_risk*2+2,:,:),[1 3]))./sum(tot_inf(1:5,:,1),1);
                        hosp(c,:,5)=(sum(x_post_week((c-1)*num_risk*2+4,:,:),[1 3])+sum(x_post_week(c*num_risk*2+4,:,:),[1 3])...
                            +sum(x_post_week((c+1)*num_risk*2+4,:,:),[1 3])+sum(x_post_week((c+2)*num_risk*2+4,:,:),[1 3])+...
                            sum(x_post_week((c+3)*num_risk*2+4,:,:),[1 3]))./sum(tot_inf(1:5,:,2),1);
                       hosp(c,:,6)=(sum(x_post_week((c-1)*num_risk*2+6,:,:),[1 3])+sum(x_post_week(c*num_risk*2+6,:,:),[1 3])...
                            +sum(x_post_week((c+1)*num_risk*2+6,:,:),[1 3])+sum(x_post_week((c+2)*num_risk*2+6,:,:),[1 3])+...
                            sum(x_post_week((c+3)*num_risk*2+6,:,:),[1 3]))./sum(tot_inf(1:5,:,3),1);
    else
                        hosp(c,:,1)=sum(x_post_week((c+3)*num_risk*2+(1:1:2)',:,:),[1 3])./tot_inf(c+4,:,1);
                        hosp(c,:,2)=sum(x_post_week((c+3)*num_risk*2+(3:1:4)',:,:),[1 3])./tot_inf(c+4,:,2);
                        hosp(c,:,3)=sum(x_post_week((c+3)*num_risk*2+(5:1:6)',:,:),[1 3])./tot_inf(c+4,:,3);
                        hosp(c,:,4)=sum(x_post_week((c+3)*num_risk*2+2,:,:),[1 3])./tot_inf(c+4,:,1);
                        hosp(c,:,5)=sum(x_post_week((c+3)*num_risk*2+4,:,:),[1 3])./tot_inf(c+4,:,2);
                        hosp(c,:,6)=sum(x_post_week((c+3)*num_risk*2+6,:,:),[1 3])./tot_inf(c+4,:,3);
   
    end
end
num_cat2=num_cat-4;
new_colors=repmat(col1,num_cat2,1);
new_colors2=repmat(col2,num_cat2,1);
ratio=zeros(2*num_risk,num_cat2,3);
for c=1:num_cat2
    for i=1:2*num_risk
    ratio(i,c,1)=shiftdim(mean(hosp(c,:,i),2));
    ratio(i,c,2)=shiftdim(quantile(hosp(c,:,i),0.025,2));
    ratio(i,c,3)=min(shiftdim(quantile(hosp(c,:,i),0.975,2)),1);
    end
end
% too few infections for last age category high risk, do not report 95% CrI
% ratio(1,num_cat2,2) = ratio(1,num_cat2,1);
% ratio(1,num_cat2,3) = ratio(1,num_cat2,1);

xbar = (1:1:num_risk*num_cat2)';
ybar=zeros(num_cat2*num_risk,3);
ybar2=zeros(num_cat2*num_risk,3);
for j=1:3
ybar(:,j)=reshape((ratio(1:3,:,j)),[num_cat2*num_risk 1]);
ybar2(:,j)=reshape((ratio(4:6,:,j)),[num_cat2*num_risk 1]);
end
annotation(fig1,'textbox',...
    [0.13032389937107 0.936910275122174 0.724235849056603 0.0564216778025243],...
    'String','A: Total infections as fraction of age-risk group population',...
    'LineStyle','none',...
    'FontSize',40,...
    'FitBoxToText','off');
hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 2: plot cumulative hospitalizations/infection by age and risk, bar charts
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
xtitle = ["[0-40)";"[40-50)";"[50,60)";"[60,70)";"[70,80)";"[80,90)";"90+"];
fig2=figure(2);
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
set(gca,'fontsize',40);
b=bar(xbar,ybar(:,1));
b.FaceColor='flat';
for j = 1:length(xbar)
    b.CData(j,:) = new_colors(j,:);
end
hold on;
b2=bar(xbar,ybar2(:,1));
b2.FaceColor='flat';
for j = 1:length(xbar)
    b2.CData(j,:) = new_colors2(j,:);
end
ylabel({'Hosp. to inf. ratio in each age-risk group'});set(gca,'Fontsize',30);

for j=1:1:length(xbar)
    aline(j)=line([xbar(j) xbar(j)],[ybar(j,2) ybar(j,3)],'Color',new_colors(j,:),'LineWidth',7);hold on;
          uistack(aline(j),'top');
    aline2(j)=line([xbar(j) xbar(j)],[ybar2(j,2) ybar2(j,3)],'Color',new_colors2(j,:),'LineWidth',7);hold on;
          uistack(aline2(j),'top');
end

hold off;
for j=1:1:length(xbar)
   %aline(j).Color='k';
   line([xbar(j) xbar(j)],[ybar(j,2) ybar(j,3)],'Color','k','LineWidth',1);hold on;
   line([xbar(j) xbar(j)],[ybar2(j,2) ybar2(j,3)],'Color','k','LineWidth',1);hold on;
end
name_RU={'Hosp. after breakthrough and re-infections high risk' 'Total hosp. high risk','Hosp. after breakthrough and re-infections medium risk','Total hosp. medium risk','Hosp. after breakthrough and re-infections low risk','Total hosp. low risk'};
lgd=legend([aline2(1) aline(1) aline2(2) aline(2) aline2(3) aline(3)],name_RU);
set(lgd,...
     'Position',[0.137346065768899 0.701047308224666 0.36562498989515 0.212357210902534],...
    'FontSize',20);
%title('Hospitalizations per infections in age-risk groups 2020-2021','FontSize',30);    
lgd.FontSize = 20;  
       ax = gca;
xticks(xbar(2:3:end));
xticklabels(xtitle) 
annotation(fig2,'textbox',...
    [0.13032389937107 0.936910275122174 0.724235849056603 0.0564216778025243],...
    'String','B: Total hosp. as fraction of inf. in each age-risk group',...
    'LineStyle','none',...
    'FontSize',40,...
    'FitBoxToText','off');
hold off;

% Export Figure 1 (with round 6 data)
set(fig1,'Units','pixels','Position',[0 0 1920 1080]);
exportgraphics(fig1,'Figures/inf_fig1_round6.eps','ContentType','vector');
exportgraphics(fig1,'Figures/inf_fig1_round6.png','Resolution',150);

% Export Figure 2, same size and legend font as Figure 1
lgd1 = findobj(fig1,'Type','legend');
lgd2 = findobj(fig2,'Type','legend');
set(lgd2,'FontSize',lgd1.FontSize,'FontName',lgd1.FontName);
set(fig2,'Units','pixels','Position',[0 0 1920 1080]);
exportgraphics(fig2,'Figures/hos.eps','ContentType','vector');
exportgraphics(fig2,'Figures/hos.png','Resolution',150);



