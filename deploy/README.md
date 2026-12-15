# Deploying the Shiny app on Kubernetes

## How it fits together

| Piece | Where it comes from | When it changes |
|---|---|---|
| R + R packages | Image built from `deploy/Dockerfile` | Rebuild only when the R version or packages change |
| App code | Cloned from GitHub (`paciorek/cirrus-onset`) by an init container at each pod start | `git push`, then restart the pod |
| Data (`data/`, `output/`) | Existing shared storage, mounted into the pod | Update the files on the storage |
| URL | Ingress (hostname, through the cluster's ingress controller) | — |

The pod runs a single R process with `shiny::runApp()` on port 3838. The Service exposes it inside the cluster, and the Ingress publishes it at your hostname.

## One-time setup

1. **Build and push the image** (from the repository root, on a machine with Docker):

   ```sh
   docker build -t paciorek/onset-shiny:r4.6.0-1 deploy/
   docker push paciorek/onset-shiny:r4.6.0-1
   ```

   Any registry the cluster can pull from works. If the image is private, add an `imagePullSecrets` entry to the Deployment.

2. **Put the data on the shared storage.** The storage must contain `data/` and `output/` at its top level, which is what unzipping `cirrus-onset-data.zip` (from `shiny/build_zip.sh`) gives. `data/` is mounted read-only. `output/` must be writable by uid 1000 (or whatever uid you set in the Deployment), because the app saves smooth fits and masks there.

3. **Edit `deploy/k8s/onset-shiny.yaml`.** Every value to change is marked `# EDIT`:
   - the image name (two places);
   - the data volume: an existing PersistentVolumeClaim name, or the NFS server and path;
   - `runAsUser` / `runAsGroup`, if the storage needs a particular uid to write `output/`;
   - the hostname and `ingressClassName`, and optionally the TLS / cert-manager lines.

4. **Apply:**

   ```sh
   kubectl apply -n <namespace> -f deploy/k8s/onset-shiny.yaml
   kubectl get pods -n <namespace> -l app=onset-shiny
   kubectl logs -n <namespace> deploy/onset-shiny -c clone-app   # shows the commit deployed
   ```

## Day-to-day

- **App change:** push to GitHub, then run

  ```sh
  kubectl rollout restart -n <namespace> deployment/onset-shiny
  ```

  To deploy a branch or tag instead of `main`, change `GIT_REF` in the YAML.
- **New R package:** add it to `install2.r` in the Dockerfile, build and push with a new tag (e.g. `r4.6.0-2`), and update the image in the YAML.
- **Test without the Ingress:** run

  ```sh
  kubectl port-forward -n <namespace> deploy/onset-shiny 3838:3838
  ```

  then open http://localhost:3838.

## Notes and assumptions

- **Base image:** the Dockerfile uses `rocker/r-ver:4.6.0`, to match your R version. If that tag isn't available, set `--build-arg R_VERSION=...`.
- **Public repo:** the GitHub repo is assumed to be public. If it's private, the clone needs a token from a Secret, e.g. `https://$(GIT_TOKEN)@github.com/...`.
- **Code version:** the pod runs whatever is pushed to GitHub, not your local working copy.
- **One replica:** one R process serves all users. A long smooth fit (large k, betar family) blocks other sessions until it finishes. That's fine for a small group of users. Running several replicas would need sticky sessions and care with writes to `output/`.
- **Websocket timeouts:** the Ingress annotations raise nginx's idle timeouts so Shiny's websocket isn't dropped after 60 s. For a different ingress controller, use its equivalent settings.
- **Validation:** the YAML passes strict validation against the Kubernetes 1.37 API schemas. The image hasn't been built or run yet.
