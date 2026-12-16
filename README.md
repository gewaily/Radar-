https://drive.google.com/drive/folders/1DybowJQaRkj2bvvxcDNHCA0lAQCBj94H 

cmd for simulinl parameter connection %%change to ur path


addpath('C:\Users\basmala\Desktop\Radar--main\simulink blocks')

which radar_params -all

p0 = radar_params(1);
info = Simulink.Bus.createObject(p0);
RadarParamsBus = evalin('base', info.busName);
assignin('base', 'RadarParamsBus', RadarParamsBus);
evalin('base', sprintf('clear %s', info.busName));

p = radar_params();
