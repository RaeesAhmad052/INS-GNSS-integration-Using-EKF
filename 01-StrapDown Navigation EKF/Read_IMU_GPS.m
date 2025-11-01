% clear;
%% Read IMU Data
IMU = load(inputFileName); %load('StandStill_IMU.txt'); 
ind_Time =3:7:72;
ind_Qv_x = 4:7:72;
ind_Qv_y = 5:7:72;
ind_Qv_z = 6:7:72;

ind_Qt_x = 7:7:72;
ind_Qt_y = 8:7:72;
ind_Qt_z = 9:7:72;
 
Time = [];
IMU_Qv_x = [];
IMU_Qv_y = [];
IMU_Qv_z = [];
IMU_Qt_x = [];
IMU_Qt_y = [];
IMU_Qt_z = [];

for j=1:length(IMU)
    Time = [Time,IMU(j,ind_Time)];
    IMU_Qv_x =[IMU_Qv_x,IMU(j,ind_Qv_x)];
    IMU_Qv_y =[IMU_Qv_y,IMU(j,ind_Qv_y)];
    IMU_Qv_z =[IMU_Qv_z,IMU(j,ind_Qv_z)];
    
    IMU_Qt_x =[IMU_Qt_x,IMU(j,ind_Qt_x)];
    IMU_Qt_y =[IMU_Qt_y,IMU(j,ind_Qt_y)];
    IMU_Qt_z =[IMU_Qt_z,IMU(j,ind_Qt_z)];
end

dT_mat = ones(3,1)*diff(Time);
Acc = [Time(1:end-1)',[IMU_Qv_x(1:end-1)',IMU_Qv_y(1:end-1)',IMU_Qv_z(1:end-1)']./dT_mat'];
Omega = [Time(1:end-1)',[IMU_Qt_x(1:end-1)',IMU_Qt_y(1:end-1)',IMU_Qt_z(1:end-1)']./dT_mat'];

Ref_data = load(inputRefFilename);  
[mm,nn] = size(Ref_data);
for kk=1:nn
    Ref_data1(kk,:) = interp1(Ref_data(:,1),Ref_data(:,kk),Time);
end

Ref_data = Ref_data1';


save('Trajectory','Time','Acc','Omega','Ref_data');