#make clean
#make cmssw -j 8
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16APV_106X_SMS.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16_106X_SMS.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL17_106X_SMS.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL18_106X_SMS.list --sms

python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16APV_106X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16_106X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL17_106X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL18_106X_SMS_FastSim.list --sms

python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16APV_106X_SMS_LLP.list --llp --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16_106X_SMS_LLP.list --llp --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL17_106X_SMS_LLP.list --llp --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL18_106X_SMS_LLP.list --llp --sms

python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22_130X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22EE_130X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer23_130X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer23BPix_130X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer24_130X_SMS_FastSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer25_130X_SMS_FastSim.list --sms

python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22_130X_SMS_FullSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22EE_130X_SMS_FullSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer23_130X_SMS_FullSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer23BPix_130X_SMS_FullSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer24_130X_SMS_FullSim.list --sms
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer25_130X_SMS_FullSim.list --sms

python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22_130X_SMS_private.list --sms --privateMC

python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22_130X_Cascades.list --cascades --privateMC
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer23BPix_130X_Cascades.list --cascades

python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16APV_106X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL16_106X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL17_106X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer20UL18_106X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22_130X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer22EE_130X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer23_130X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer23BPix_130X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer24_130X.list 
python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer25_130X.list

#python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer16_102X.list 
#python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Fall17_102X.list 
#python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Autumn18_102X.list 
#python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Summer16_102X_SMS.list --sms 
#python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Fall17_102X_SMS.list --sms 
#python3 scripts/condor_submit_nano_connect_histograms.py --force -list samples/NANO/Lists/Autumn18_102X_SMS.list --sms 
