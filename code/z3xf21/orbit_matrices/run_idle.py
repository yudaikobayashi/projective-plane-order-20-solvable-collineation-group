import subprocess,sys
# run a command at IDLE priority (0x40)
p=subprocess.run(sys.argv[1:],creationflags=0x40)
sys.exit(p.returncode)
