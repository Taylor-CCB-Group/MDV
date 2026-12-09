import {
  Callout,
  Card,
  CardBody,
  CardHeader,
  Divider,
  Grid,
  H1,
  H2,
  Pill,
  Row,
  Stack,
  Table,
  Text,
  useHostTheme,
} from "cursor/canvas";

type Rating = "Strong" | "Partial" | "Weak" | "N/A";

function RatingCell({ value }: { value: Rating }) {
  const active = value === "Strong";
  return (
    <Pill active={active} size="sm" title={value}>
      {value}
    </Pill>
  );
}

const MATRIX_ROWS: Array<{
  dimension: string;
  ratings: [Rating, Rating, Rating, Rating, Rating];
}> = [
  {
    dimension: "Browser / no-install viewing",
    ratings: ["Strong", "Strong", "Weak", "Partial", "Strong"],
  },
  {
    dimension: "Linked multi-view exploration",
    ratings: ["Strong", "Strong", "Partial", "Weak", "Partial"],
  },
  {
    dimension: "Spatial imaging (Viv / layers)",
    ratings: ["Strong", "Strong", "Strong", "Weak", "Partial"],
  },
  {
    dimension: "Desktop deep analysis / plugins",
    ratings: ["Weak", "Weak", "Strong", "Partial", "Weak"],
  },
  {
    dimension: "Workflow / batch compute",
    ratings: ["Weak", "Weak", "Partial", "Strong", "Weak"],
  },
  {
    dimension: "Multi-user auth + project catalog",
    ratings: ["Strong", "Weak", "Weak", "Strong", "Strong"],
  },
  {
    dimension: "NL / LLM assistant",
    ratings: ["Strong", "Weak", "Weak", "Partial", "Weak"],
  },
  {
    dimension: "Static share / embed",
    ratings: ["Strong", "Strong", "Weak", "Partial", "Partial"],
  },
  {
    dimension: "Ecosystem standards (AnnData / SpatialData / Zarr)",
    ratings: ["Strong", "Strong", "Partial", "Partial", "Partial"],
  },
  {
    dimension: "Typical scale story",
    ratings: ["Strong", "Strong", "Partial", "Strong", "Partial"],
  },
];

const PLAYERS: Array<{
  name: string;
  role: string;
  what: string;
  wins: string;
  loses: string;
}> = [
  {
    name: "MDV",
    role: "Platform",
    what: "Browser multiomics + spatial viz: linked datasources, views, optional portal + ChatMDV.",
    wins: "Interactive analysis, storytelling, deployable projects (slim toolkit or Docker portal).",
    loses: "Not a workflow engine; not a desktop microscopy IDE.",
  },
  {
    name: "Vitessce",
    role: "Closest peer",
    what: "Config-driven web viz components for single-cell and spatial; common in atlases.",
    wins: "Embed in portals; coordinated views from declarative config.",
    loses: "Host must supply auth, catalog, and product UX; less project-portal product surface.",
  },
  {
    name: "napari",
    role: "Desktop",
    what: "Local imaging viewer with deep plugin ecosystem for microscopy workflows.",
    wins: "Power users, pixel-level analysis, offline heavy imaging on a workstation.",
    loses: "Not a shared web portal; collaboration and no-install viewing are secondary.",
  },
  {
    name: "Galaxy",
    role: "Workflows",
    what: "Web platform for reproducible analysis pipelines and compute at scale.",
    wins: "Batch tools, histories, institutional compute; analysis ownership.",
    loses: "Interactive multiomics storytelling and spatial imaging UX are not the core.",
  },
  {
    name: "CELLxGENE",
    role: "Discovery",
    what: "CZI hosted atlas for browsing published single-cell datasets (Census + Explorer).",
    wins: "Public dataset discovery, curated catalogs, polished fixed exploration UX at atlas scale.",
    loses: "Dataset-bound hosted product; limited custom multi-table project authoring vs a general MDV deploy.",
  },
];

export default function MDVCompetitiveLandscape() {
  const theme = useHostTheme();

  return (
    <Stack gap={20} style={{ padding: 20 }}>
      <Stack gap={8}>
        <H1>MDV competitive landscape</H1>
        <Text tone="secondary">
          MDV sits between toolkit viewers and hosted atlases — browser scale
          plus linked multi-table storytelling, with SpatialData as stack not
          competitor.
        </Text>
      </Stack>

      <Stack gap={8}>
        <H2>Capability matrix</H2>
        <Text size="small" tone="tertiary">
          Judgments for internal planning (Strong / Partial / Weak / N/A).
        </Text>
        <Table
          stickyHeader
          striped
          headers={[
            "Dimension",
            "MDV",
            "Vitessce",
            "napari",
            "Galaxy",
            "CELLxGENE",
          ]}
          rows={MATRIX_ROWS.map((row) => [
            <Text key={row.dimension} weight="medium" size="small" as="span">
              {row.dimension}
            </Text>,
            ...row.ratings.map((r, i) => (
              <RatingCell key={`${row.dimension}-${i}`} value={r} />
            )),
          ])}
        />
      </Stack>

      <Stack gap={8}>
        <H2>Positioning</H2>
        <Grid columns={3} gap={12}>
          {PLAYERS.map((p) => (
            <Card key={p.name}>
              <CardHeader
                trailing={
                  <Pill active={p.name === "MDV"} size="sm">
                    {p.role}
                  </Pill>
                }
              >
                {p.name}
              </CardHeader>
              <CardBody>
                <Stack gap={8}>
                  <Text size="small">{p.what}</Text>
                  <Divider />
                  <Text size="small" weight="semibold" as="span">
                    Wins when
                  </Text>
                  <Text size="small" tone="secondary">
                    {p.wins}
                  </Text>
                  <Text size="small" weight="semibold" as="span">
                    Loses when
                  </Text>
                  <Text size="small" tone="secondary">
                    {p.loses}
                  </Text>
                </Stack>
              </CardBody>
            </Card>
          ))}
        </Grid>
      </Stack>

      <Callout tone="info" title="MDV wedge">
        Linked multi-datasource storytelling at ~millions of cells; dual slim
        toolkit vs Docker portal; ChatMDV; SpatialData-first spatial path.
      </Callout>

      <Grid columns={2} gap={12}>
        <Stack gap={6}>
          <H2>Watch</H2>
          <Text size="small" tone="secondary">
            Vitessce mindshare in atlas stacks; napari for local microscopy
            power users; Galaxy owns pipelines; CELLxGENE owns public single-cell
            discovery UX.
          </Text>
        </Stack>
        <Stack gap={6}>
          <H2>Implication</H2>
          <Text size="small" tone="secondary">
            Compete on interactive analysis and deployable project UX vs hosted
            atlases; integrate/interop with Galaxy and napari rather than replace
            them.
          </Text>
        </Stack>
      </Grid>

      <Row gap={8} align="center">
        <Text
          size="small"
          tone="quaternary"
          style={{ color: theme.text.quaternary }}
        >
          Internal planning · capability judgments from public positioning + MDV
          docs · not a market-share study
        </Text>
      </Row>
    </Stack>
  );
}
