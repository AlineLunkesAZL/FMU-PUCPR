@echo off
REM Gera GreenRoofFMU.fmu (pip install pythonfmu)
pythonfmu build -f greenroof_fmu.py fasst_adaptador.py fasst requirements.txt
