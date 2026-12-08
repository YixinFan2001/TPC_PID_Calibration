
cd Training-Neural-Networks
cp ../config.json config.json -f
python3 Training.py 2>&1 | tee ./Log/$(date "+%Y-%m-%d").log

cd ../
python3 com.py
#singularity exec /data2/mili/container/o2p_container.sif python3  /home/mili/AliTPCPIDCalib/Training-Neural-Networks/Training.py 2>$1 | tee ./Log/$(data "+%Y-%m-%d").log
