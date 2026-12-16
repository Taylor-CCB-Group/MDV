import { serveWorkerQueries } from "@/lib/workerPool";
import { computeRasterHistogram } from "./rasterHistogram";

serveWorkerQueries(computeRasterHistogram);
