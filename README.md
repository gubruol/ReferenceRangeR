# ReferenceRangeR

A digital tool designed for the estimation and verification of reference intervals using real-world laboratory data.
Built in R with the Shiny framework, the tool enables users to analyze test results from xlsx and csv imports as well as via simple copy-and-paste input. The tool integrates multiple statistical methods, including refineR, TMC, TML, kosmic, and reflimR, and supports sex- and age-based stratification tools and a dynamic drift detection algorithm. It provides automated data cleaning, visualization, and analysis. Sex-based differences are visualized using violin and boxplots, while statistical significance is assessed by non-parametric tests. Age stratification is guided by an iterative algorithm that merges age groups based on minimal median deviation within a user-defined number of bins, compared against dataset-derived uncertainty thresholds. The application is accessible via a public web interface and offers a Docker-based installation for secure, local deployment.

### Screenshot
<img width="1417" height="924" alt="image" src="https://github.com/user-attachments/assets/4e5720ee-d954-4946-8f0f-3f1454adaa48" />

## Homepage (Demo)
https://kc.uol.de/referenceranger/

## Docker Installation
You can run ReferenceRangeR locally using Docker. This setup is recommended for secure, isolated deployment. Note: Only supported on x64 (Intel/AMD) platforms. Not compatible with ARM-based systems like Raspberry Pi.
### Prerequisites
[Install Docker](https://docs.docker.com/get-started/) for your operating system.

### Start the App
Open a terminal or command prompt and run:
```
docker run -d -p 80:3838 --name referenceranger gubruol/referenceranger:latest
```
This will download the latest Docker image and map the container to local port 80.

### Access the App
Open your browser and access the tool at http://localhost

#### Licence
The MIT License in this repository does not apply to the UMO logo (umo.svg)
