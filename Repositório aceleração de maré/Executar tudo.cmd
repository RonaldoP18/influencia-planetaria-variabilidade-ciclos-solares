@echo off
chcp 65001 >nul
cd /d "%~dp0"
if exist ".venv\Scripts\activate.bat" call ".venv\Scripts\activate.bat"
python "Códigos de análise\executar_analises.py" --etapas todas --processos 2 --sem-tiff
if errorlevel 1 echo A execução encontrou um erro. Consulte a mensagem acima.
pause
