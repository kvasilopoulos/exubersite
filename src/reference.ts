// The R reference as synced from exuber, with the paths of files in docs/
// ("See docs/monitoring.md") turned into words: a reader of the site cannot
// open them, and the pages link to the replication note themselves.
import raw from "./data/reference.json";

const reference: typeof raw = JSON.parse(
  JSON.stringify(raw).replace(/docs\/[\w-]+\.md/g, "the replication note"),
);
export default reference;
