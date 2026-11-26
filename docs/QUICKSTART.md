# Quick start: run WormTransgeneBuilder on your own computer

This page is for biologists. You do not need to know R or programming. You type **one command**, once; after that, you start the
app with a mouse click. Everything runs on your own computer: your sequences are not sent anywhere, and nothing depends on a web
server that someone has to keep running.

**You need:** a Windows, Mac or Linux computer with at least 8 GB of memory and about 5 GB of free disk space, an internet
connection for the first download (about 500 MB), and the free program **Docker Desktop** (step 1).

## 1. Install Docker Desktop (once)

Docker Desktop is a program that runs ready-made "boxes" containing software, so that you do not have to install R and
other tools yourself. WormTransgeneBuilder is delivered as such a box (called an *image*).

1. Go to <https://www.docker.com/products/docker-desktop/> and download the installer for your computer.
   * **Mac:** choose the version for your chip. Click the Apple menu, then *About This Mac*. If it says **Apple M1, M2, M3 or M4**,
     choose *Apple Silicon*. If it says **Intel**, choose *Intel chip*.
   * **Windows:** choose *Windows*. The installer may ask to turn on "WSL 2" or "virtualization" and to restart the computer;
     accept. (If Docker says that virtualization is switched off in the BIOS, ask your IT support.)
2. Install it like any other program, then **open Docker Desktop** and wait until it says that the engine is running (a green
   "Engine running" at the bottom left). You can skip signing in or creating an account if it lets you.
3. Leave Docker Desktop open (it can be minimized) whenever you use WormTransgeneBuilder.

Docker Desktop is free for personal use, education and small companies; check Docker's terms for your institution. Other programs
that run images (for example Podman Desktop or Rancher Desktop) also work, but these instructions assume Docker Desktop.

## 2. Start WormTransgeneBuilder (the first time)

1. Open a **terminal**: on a Mac, press Command + Space, type `Terminal` and press Enter. On Windows, click Start, type
   `PowerShell` and press Enter. On Linux, open your terminal program. A window with a blinking cursor opens.
2. Copy this whole line, paste it into the terminal window and press Enter:

```
docker run -d --name wormtransgenebuilder -p 3838:3838 ghcr.io/christianfj/wormtransgenebuilderv2:latest
```

3. **The first time**, the computer downloads the app (about 500 MB, a few minutes). The terminal then prints a long line of
   letters and digits, and the cursor comes back. That is all: the app is now running in the background.
   (On a Mac with an Apple chip, a yellow *"platform linux/amd64 does not match"* warning may appear. It is harmless; the app
   still works, a little slower, until a native version is published.)
4. Open your web browser (Chrome, Firefox, Safari or Edge) and go to **<http://localhost:3838>**. After a few seconds you should see
   the WormTransgeneBuilder page. The **About** tab shows the version.

The app needs an internet connection to draw the colored sequence display (it loads a small display library). The calculations
themselves run on your computer.

## 3. Use it

Paste a coding sequence (DNA or protein, up to 20 kb) on the left, choose the options you want, and click **Optimize
Sequence**. The result appears on the right, with the sequence colored by feature (promoter, introns, tags, restriction sites,
piRNA matches). Use the download buttons to save an annotated **GenBank file**, which opens in ApE, Benchling and similar programs.
What each option does is explained in [METHODS.md](METHODS.md). Please check a design before you order synthesis.

## 4. Stop it and start it again

You do not need the terminal after the first time.

* **Open Docker Desktop**, click **Containers** on the left. You will see `wormtransgenebuilder`. Click the **square (stop)**
  button to stop it, and the **triangle (start)** button to start it again. After starting, wait about 10 seconds and reload the page
  in your browser. (After you restart the computer, you start it the same way.)
* Docker Desktop must be open for the app to work.
* To see messages from the app (useful when something goes wrong), click the container's name, then the **Logs** tab.

## 5. Get a newer version

When a new version is published, paste these lines one after the other into the terminal. Your old settings are not needed.

```
docker rm -f wormtransgenebuilder
docker pull ghcr.io/christianfj/wormtransgenebuilderv2:latest
docker run -d --name wormtransgenebuilder -p 3838:3838 ghcr.io/christianfj/wormtransgenebuilderv2:latest
```

For a design that must be reproducible exactly, use a fixed version instead of `latest`, for example
`ghcr.io/christianfj/wormtransgenebuilderv2:v2.0.0`, and quote that version with your methods (it is also printed on the **About** tab).
All versions are listed on the GitHub page, and every version is archived on Zenodo (doi:10.5281/zenodo.23395184).

## If something goes wrong

| What you see | What to do |
|---|---|
| `Cannot connect to the Docker daemon`, `docker: command not found`, or "is the docker daemon running?" | Docker Desktop is not open yet. Open it and wait for "Engine running", then try again. |
| `port is already allocated` or `address already in use` | Another program uses port 3838. Use another number for the first one, for example `-p 8080:3838`, and open `http://localhost:8080` instead. |
| `The container name "/wormtransgenebuilder" is already in use` | It is already installed. Start it in Docker Desktop (Containers, triangle button), or remove it with `docker rm -f wormtransgenebuilder` and run the command again. |
| The page does not open | Wait 20 seconds and reload. In Docker Desktop, check that the container is *Running*, and look at its **Logs** for the line `Listening on http://0.0.0.0:3838`. |
| The colored sequence does not appear | You are offline, or a firewall blocks `cdn.jsdelivr.net`. Connect to the internet (see the note in step 2). |
| It is slow, or a design with 20 kb fails | In Docker Desktop, open **Settings, Resources** and give Docker at least 4 GB of memory (6 GB or more is better), then *Apply & restart*. |
| The download of the app fails at your institution | The network may block the download site (`ghcr.io`). Download the saved copy of the image from the Zenodo page instead and load it with `docker load` (see [REPRODUCIBILITY.md](REPRODUCIBILITY.md)). |
| On Windows: a message about WSL or virtualization | Follow Docker Desktop's instructions, restart the computer, and open Docker Desktop again. |

## Other ways to run it

* **Without Docker, from R** (for people who use R): see the README.
* **On a server for a whole lab:** see [DEPLOYMENT.md](DEPLOYMENT.md).
* **Exactly the version of a publication, years later:** see [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## To cite

Please cite the software with the DOI that is shown in the README (and in `CITATION.cff`), and the manuscript when it is published.
