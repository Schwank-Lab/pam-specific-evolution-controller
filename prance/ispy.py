import requests
import threading
import subprocess
import time

class SpyRecorder:
    def __init__(self, url="http://localhost:8090/video.mp4?size=640x480",
                  output_file='output.mp4', log_file='ffmpeg_output.log'):
        self.url = url
        self.output_file = output_file
        self.log_file = log_file
        self.is_recording = False
        self.thread = None
        self.process = None

    def start(self):
        if not self.is_recording:
            self.is_recording = True
            self.thread = threading.Thread(target=self._record)
            self.thread.start()
        else:
            raise ValueError("Already recording")

    def stop(self):
        if self.is_recording:
            self.is_recording = False
            self.thread.join()
            self._stop_process()
        else:
            raise ValueError("Not recording")

    def _record(self):
        cmd = f"ffmpeg -i {self.url} -c copy -f mp4 -y {self.output_file}"
        
        # Open log file for writing FFmpeg output
        with open(self.log_file, 'w') as log:
            self.process = subprocess.Popen(cmd, shell=True, stdin=subprocess.PIPE, 
                                            stdout=log, stderr=log)
        
            while self.is_recording:
                time.sleep(1)

    def _stop_process(self):
        if self.process is not None:
            try:
                if self.process.stdin and not self.process.stdin.closed:
                    self.process.stdin.write(b'q')
                    self.process.stdin.flush()
                self.process.wait()
            except OSError as e:
                print(f"Error while stopping the process: {e}")
            finally:
                self.process = None

import time

if __name__ == '__main__':
    url = "http://localhost:8090/video.mp4?size=640x480"
    recorder = SpyRecorder(url, "output.mp4")

    recorder.start()
    # Record for a specific amount of time (e.g., 10 seconds)
    time.sleep(10)
    recorder.stop()