import { serveWorkerQueries } from "@/lib/workerPool";
import { computeColumnHistogram } from "@/react/utils/histogram";

serveWorkerQueries(computeColumnHistogram);
