function update_dictionary()
p_struct = radar_params(1);
dd = Simulink.data.dictionary.open('radar_data.sldd');
sec = getSection(dd,'Design Data');
info = Simulink.Bus.createObject(p_struct);
newBus = evalin('base',info.busName);
evalin('base',sprintf('clear %s',info.busName));
setValue(getEntry(sec,'RadarParamsBus'),newBus);
pp = Simulink.Parameter(p_struct);
pp.DataType = 'Bus: RadarParamsBus';
setValue(getEntry(sec,'p'),pp);
saveChanges(dd);
close(dd);
end
