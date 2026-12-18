% load data
close all;
clear all;
load Data/vac1
load Data/pop %H, M, L 0-4, 5-9, 10-19, ... 90+
% drop data stating Jan 2022
vac1=vac1(1:446,:);
num_weeks = size(unique(vac1.week),1);
num_cat   = 11; 
age=  sort(unique(vac1.age));
num_age = size(age,1);
count_age = zeros(num_age,1);
for c=1:num_age
    count_age(c) = size(find(vac1.age==age(c)),1);
end
% find index 60+ and distribute according to population 60+
ix = find(vac1.age=="[60,Inf)");
tab1 = vac1(1:4,:);
tab1.age = [age(7);age(9);age(11);age(12)];
tab2= round((1/sum(pop(8:11,:),"all"))*vac1.total(ix)*pop(8:11,:));
tab1.high = tab2(:,1);
tab1.medium = tab2(:,2);
tab1.low  = tab2(:,3);
tab1.total= sum(tab2,2);
% delete [60,+), append tab1 data and sort
vac1(ix,:)=[];
vac1 = [vac1;tab1];
vac1 = sortrows(vac1);

ix = find(vac1.age=="[70,Inf)");
tab1 = repmat(vac1(ix,:),3,1);
tab1.age = [age(9);age(11);age(12)];
tab2= round((1/sum(pop(9:11,:),"all"))*vac1.total(ix)*pop(9:11,:));
tab1.high = tab2(:,1);
tab1.medium = tab2(:,2);
tab1.low  = tab2(:,3);
tab1.total= sum(tab2,2);
% delete [60,+), append tab1 data and sort
vac1(ix,:)=[];
vac1 = [vac1;tab1];
vac1 = sortrows(vac1);
% check that all bundled age categories have been unbundled
age=  sort(unique(vac1.age));
% drop vaccines in age [5,10) as very few (17 vaccines)
ix = find(vac1.age=="[5,10)");
vac1(ix,:) = [];

% find observations for which all risk group info is missing, and fill in
% proportionately to sample size
age=  sort(unique(vac1.age));
ix_pop = (3:1:size(pop,1))';
pop_n = pop(ix_pop,:);
ix = find(isnan(vac1.high) & isnan(vac1.medium) & isnan(vac1.low));


    for j=1:size(age,1)
    ix2 = intersect(ix,find(vac1.age==age(j)),"stable");
    if isempty(ix2)==0
       vac1.high(ix2) = round(vac1.total(ix2)*(pop(j,1)/sum(pop(j,:),2)));
        vac1.medium(ix2) = round(vac1.total(ix2)*(pop(j,2)/sum(pop(j,:),2)));
        vac1.low(ix2) = vac1.total(ix2)-vac1.high(ix2)-vac1.medium(ix2) ;
    end
    end


% find where medium and high data were added up in the "high column" and
% fill in prop
ix = find(isnan(vac1.medium));

    for j=1:size(age,1)
    ix2 = intersect(ix,find(vac1.age==age(j)),"stable");
    if isempty(ix2)==0
       vac1.medium(ix2) = round(vac1.high(ix2)*(pop(j,2)/sum(pop(j,1:2),2)));
        vac1.high(ix2) = vac1.total(ix2) -vac1.low(ix2)-vac1.medium(ix2);
    end
    end
 vax.high = reshape([vac1.high],9,50);
 vax.medium = reshape([vac1.medium],9,50);
  vax.low = reshape([vac1.low],9,50);
  vac2 = cat(3,vax.high,vax.medium, vax.low);
 % create daily data by dividing by 7
 nn = datenum('02-jan-2022')-datenum('27-feb-2020')+1;
 n1 = 50*7;
 vac = zeros(n1,3,9);
 for i=1:45
 vac(7*(i-1)+2:7*(i-1)+7,:,:) = repmat(round(permute(vac2(:,i,:)/7,[2,3,1])),6,1,1);
 vac(7*(i-1)+1,:,:) =permute(vac2(:,i,:),[2,3,1]) - 6*vac(7*(i-1)+2,:,:); % monday rest of vaccines
 end
 vac = cat(1,zeros(nn-n1,3,9),vac);
 % add column for 0-4 year olds, not vaccinated
 vacc=zeros(nn,3,11);
 vacc(:,:,3:11)=vac;
 vac = vacc;
 %save("vac.mat","vac"); 
 
 %writetable(vac);