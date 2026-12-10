#!/bin/bash

# MDV Cross-Platform Setup Script
# Compatible with Windows WSL, macOS, and Linux

set -e

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color
DEPLOYMENT_NAME="mdv"
DEPLOY_MODE="replace"
APP_PORT="5055"
ENV_FILE=".env"
POSTGRES_MODE="dedicated"
REUSE_DB_CONTAINER="mdv-db"
REUSE_DB_NETWORK=""
DB_SCHEMA=""
DB_NAME="mdv"
SHARED_DB_NETWORK="mdv-shared-db"
SHARED_DB_HOST_PATH="./mdv-data/postgres-shared"
STORAGE_MODE="create"
HOST_DATA_PATH=""
RESET_DATA_VOLUME="0"
PREVIOUS_STORAGE_MODE=""
PREVIOUS_HOST_DATA_PATH=""
REMOVE_OLD_HOST_PATH="0"
REMOVE_OLD_VOLUME="0"
PREV_DB_BACKEND=""
PREV_DB_HOST=""
PREV_DB_SCHEMA=""
PREV_DB_USER=""
PREV_DB_NAME=""
UI_MODE="terminal"

usage() {
  echo "Usage: ./deploy.sh [--gui]"
  echo
  echo "Sets up or updates a local MDV deployment with Docker Compose."
  echo
  echo "Options:"
  echo "  --gui       ask each question in a zenity dialog instead of the terminal"
  echo "  -h, --help  show this help"
}

for arg in "$@"; do
  case "$arg" in
    --gui) UI_MODE="gui" ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $arg" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ "$UI_MODE" == "gui" ]] && ! command -v zenity >/dev/null 2>&1; then
  echo -e "${RED}Error: --gui needs zenity. Install it with your package manager, or run without --gui.${NC}" >&2
  exit 1
fi

# Prompts and messages. Messages go to stderr, so they never land in the .env file
# that create_or_validate_env_file writes from stdout. Answers come back on stdout.

# Cancelling a dialog in a command substitution exits only the subshell, so it signals the main shell.
trap 'echo "Deployment cancelled." >&2; exit 1' USR1
ui_cancel() {
  kill -USR1 "$$"
  exit 1
}

ui_status() {
  echo -e "${BLUE}$1${NC}" >&2
}

ui_notice() {
  if [[ "$UI_MODE" == "gui" ]]; then
    zenity --info --title="MDV deployment" --text="$1" || true
  else
    echo -e "${YELLOW}$1${NC}" >&2
  fi
}

ui_success() {
  echo -e "${GREEN}✓ $1${NC}" >&2
}

ui_error() {
  if [[ "$UI_MODE" == "gui" ]]; then
    zenity --error --title="MDV deployment" --text="$1" || true
  fi
  echo -e "${RED}Error: $1${NC}" >&2
}

# ui_ask PROMPT [DEFAULT]: prints the answer, or DEFAULT when the answer is empty.
ui_ask() {
  local prompt=$1
  local default_value=${2:-}
  local answer=""
  if [[ "$UI_MODE" == "gui" ]]; then
    answer=$(zenity --entry --title="MDV deployment" --text="$prompt" --entry-text="$default_value") || ui_cancel
  elif [[ -n "$default_value" ]]; then
    read -r -p "$prompt [$default_value]: " answer
  else
    read -r -p "$prompt: " answer
  fi
  echo "${answer:-$default_value}"
}

# ui_secret PROMPT [DEFAULT]: like ui_ask, without showing what is typed.
ui_secret() {
  local prompt=$1
  local default_value=${2:-}
  local answer=""
  if [[ "$UI_MODE" == "gui" ]]; then
    answer=$(zenity --password --title="$prompt") || ui_cancel
  else
    read -r -s -p "$prompt [$default_value]: " answer
    echo >&2
  fi
  echo "${answer:-$default_value}"
}

# ui_confirm QUESTION DEFAULT: succeeds on yes. DEFAULT is y or n.
ui_confirm() {
  local question=$1
  local default_answer=$2
  local answer=""
  if [[ "$UI_MODE" == "gui" ]]; then
    if [[ "$default_answer" == "y" ]]; then
      zenity --question --title="MDV deployment" --text="$question"
    else
      zenity --question --title="MDV deployment" --text="$question" --default-cancel
    fi
    return
  fi
  if [[ "$default_answer" == "y" ]]; then
    read -r -p "$question (Y/n): " answer
  else
    read -r -p "$question (y/N): " answer
  fi
  answer=$(echo "${answer:-$default_answer}" | tr '[:upper:]' '[:lower:]' | xargs)
  [[ "$answer" == "y" || "$answer" == "yes" ]]
}

# ui_choose PROMPT DEFAULT OPTION...: prints one of the options. An unknown answer falls back to DEFAULT.
ui_choose() {
  local prompt=$1
  local default_value=$2
  shift 2
  local answer=""
  local option
  if [[ "$UI_MODE" == "gui" ]]; then
    local rows=()
    for option in "$@"; do
      if [[ "$option" == "$default_value" ]]; then rows+=(TRUE "$option"); else rows+=(FALSE "$option"); fi
    done
    answer=$(zenity --list --radiolist --title="MDV deployment" --text="$prompt" \
      --column="Select" --column="Option" "${rows[@]}") || ui_cancel
  else
    local options_text
    options_text=$(IFS=/; echo "$*")
    read -r -p "$prompt ($options_text) [$default_value]: " answer
  fi
  answer=$(echo "${answer:-$default_value}" | tr '[:upper:]' '[:lower:]' | xargs)
  for option in "$@"; do
    if [[ "$answer" == "$option" ]]; then
      echo "$answer"
      return
    fi
  done
  ui_notice "Unknown choice '$answer'. Using $default_value."
  echo "$default_value"
}

# Logo
echo -e "${BLUE}"
echo "  __  __  _____   __      __"
echo " |  \/  | |  __ \ \ \    / /"
echo " | \  / | | |  | | \ \  / / "
echo " | |\/| | | |  | |  \ \/ /  "
echo " | |  | | | |__| |   \  /   "
echo " |_|  |_| |_____/     \/    "
echo ""
echo "Multi-Dimensional Viewer Setup"
echo -e "${NC}"

# Check if command exists
command_exists() {
    command -v "$1" >/dev/null 2>&1
}
# Docker checks
check_docker() {
    ui_status "Checking Docker installation..."

    if ! command_exists docker; then
        ui_error "Docker is not installed."
        exit 1
    fi

    if ! docker info >/dev/null 2>&1; then
        ui_error "Docker daemon is not running."
        exit 1
    fi

    if ! command_exists docker-compose && ! docker compose version >/dev/null 2>&1; then
        ui_error "Docker Compose is not available."
        exit 1
    fi

    ui_success "Docker is properly installed and running"
}

# Function to check for existing Docker containers, volumes, or networks
check_existing_service() {
  echo -e "${BLUE}Checking for existing MDV containers, volumes, or networks...${NC}"

  # Look for MDV containers, volumes, or networks
  existing_containers=$(docker ps -aq --filter "name=mdv")
  existing_volumes=$(docker volume ls -q --filter "name=mdv")
  existing_networks=$(docker network ls -q --filter "name=mdv")

  if [[ -n "$existing_containers" || -n "$existing_volumes" || -n "$existing_networks" ]]; then
    echo -e "${RED}✗ Error: Existing MDV Docker containers, volumes, or networks detected.${NC}"
    echo -e "${YELLOW}To remove them safely, run the following command:${NC}"
    echo
    echo -e "${BLUE}docker compose -p mdv down --remove-orphans${NC}"
    echo -e "${YELLOW}⚠ If you also want to delete volumes (this will erase database/data), run:${NC}"
    echo -e "${BLUE}docker compose -p mdv down -v --remove-orphans${NC}"
    echo
    exit 1
  else
    echo -e "${GREEN}✓ No conflicting MDV Docker containers, volumes, or networks found${NC}"
  fi
}

prompt_deployment_settings() {
  get_next_available_port() {
    local port=5055
    while docker ps --format "{{.Ports}}" | grep -E "(0.0.0.0|\\[::\\]):${port}->" >/dev/null; do
      port=$((port + 1))
    done
    echo "$port"
  }
  get_existing_deployment_port() {
    local ports_line=""
    ports_line=$(docker ps \
      --filter "label=com.docker.compose.project=${DEPLOYMENT_NAME}" \
      --filter "label=com.docker.compose.service=mdv_app" \
      --format "{{.Ports}}" | head -n 1)
    local port_pattern='(0\.0\.0\.0|\[::\]|::):([0-9]+)->5055'
    if [[ "$ports_line" =~ $port_pattern ]]; then
      echo "${BASH_REMATCH[2]}"
    fi
  }
  get_existing_storage_mount() {
    local app_container="${DEPLOYMENT_NAME}-mdv_app-1"
    local mount_type=""
    local mount_source=""
    if docker container inspect "$app_container" >/dev/null 2>&1; then
      mount_type=$(docker inspect -f '{{range .Mounts}}{{if eq .Destination "/app/mdv"}}{{.Type}}{{end}}{{end}}' "$app_container")
      mount_source=$(docker inspect -f '{{range .Mounts}}{{if eq .Destination "/app/mdv"}}{{.Source}}{{end}}{{end}}' "$app_container")
      if [[ -n "$mount_type" ]]; then
        echo "${mount_type}|${mount_source}"
      fi
    fi
  }

  DEPLOYMENT_NAME=$(ui_ask "Deployment name" "mdv")

  if docker ps -aq --filter "label=com.docker.compose.project=${DEPLOYMENT_NAME}" | grep -q .; then
    DEPLOY_ACTION=$(ui_choose "Deployment '${DEPLOYMENT_NAME}' exists. Action" "redeploy" redeploy rename exit)
    if [[ "$DEPLOY_ACTION" == "exit" ]]; then
      ui_status "Exiting deployment."
      exit 0
    elif [[ "$DEPLOY_ACTION" == "rename" ]]; then
      new_deployment_name=$(ui_ask "New deployment name")
      if [[ -z "$new_deployment_name" ]]; then
        ui_error "Deployment name cannot be empty."
        exit 1
      fi
      DEPLOYMENT_NAME="$new_deployment_name"
      if docker ps -aq --filter "label=com.docker.compose.project=${DEPLOYMENT_NAME}" | grep -q .; then
        ui_error "Deployment '${DEPLOYMENT_NAME}' already exists. Choose a different name."
        exit 1
      fi
      DEPLOY_MODE="new"
    else
      DEPLOY_MODE="replace"
    fi
  else
    DEPLOY_MODE="new"
    ui_notice "No existing deployment found for '${DEPLOYMENT_NAME}'. Using new mode."
  fi

  DEFAULT_STORAGE_MODE="create"
  PREVIOUS_STORAGE_MOUNT=$(get_existing_storage_mount)
  if [[ -n "$PREVIOUS_STORAGE_MOUNT" ]]; then
    PREVIOUS_STORAGE_TYPE=${PREVIOUS_STORAGE_MOUNT%%|*}
    PREVIOUS_STORAGE_SOURCE=${PREVIOUS_STORAGE_MOUNT#*|}
    if [[ "$PREVIOUS_STORAGE_TYPE" == "bind" ]]; then
      PREVIOUS_STORAGE_MODE="host"
      PREVIOUS_HOST_DATA_PATH="$PREVIOUS_STORAGE_SOURCE"
      DEFAULT_STORAGE_MODE="host"
    elif [[ "$PREVIOUS_STORAGE_TYPE" == "volume" ]]; then
      PREVIOUS_STORAGE_MODE="reuse"
      DEFAULT_STORAGE_MODE="reuse"
    fi
  elif [[ "$DEPLOY_MODE" == "replace" ]] && docker volume inspect "${DEPLOYMENT_NAME}_mdv-data" >/dev/null 2>&1; then
    DEFAULT_STORAGE_MODE="reuse"
    PREVIOUS_STORAGE_MODE="reuse"
  fi

  APP_PORT_DEFAULT=$(get_next_available_port)
  if [[ "$DEPLOY_MODE" == "replace" ]]; then
    EXISTING_APP_PORT=$(get_existing_deployment_port)
    if [[ -n "$EXISTING_APP_PORT" ]]; then
      APP_PORT_DEFAULT="$EXISTING_APP_PORT"
      ui_notice "Detected existing app port ${APP_PORT_DEFAULT} for '${DEPLOYMENT_NAME}'."
    fi
  fi
  APP_PORT=$(ui_ask "Application host port" "$APP_PORT_DEFAULT")

  ENV_FILE=".env.${DEPLOYMENT_NAME}"
}


# Function to create or validate the .env file
create_or_validate_env_file() {
  env_file="$ENV_FILE"

  if [ ! -f "$env_file" ]; then
    ui_status "$env_file does not exist. Creating it now..."
    touch "$env_file"
  fi

  # Source existing .env file to retain values
  if [ -f "$env_file" ]; then
    # Windows CRLF line endings break `source` (": command not found")
    if grep -q $'\r' "$env_file" 2>/dev/null; then
      sed -i.bak $'s/\r$//' "$env_file"
    fi
    # shellcheck disable=SC1090
    source "$env_file"
  fi
  PREV_DB_BACKEND="${DB_BACKEND:-}"
  PREV_DB_HOST="${DB_HOST:-}"
  PREV_DB_SCHEMA="${DB_SCHEMA:-}"
  PREV_DB_USER="${DB_USER:-}"
  PREV_DB_NAME="${DB_NAME:-}"

  # Prints VAR_NAME=value for the .env file
  prompt_variable() {
    local var_name=$1
    local hide_value=$2
    local default_value=${3:-}
    local new_value=""

    if [ "$hide_value" == "true" ]; then
        new_value=$(ui_secret "Enter value for $var_name" "$default_value")
    else
        new_value=$(ui_ask "Enter value for $var_name" "$default_value")
    fi

    echo "$var_name=$new_value"
  }

  ensure_shared_postgres() {
    if docker container inspect "$REUSE_DB_CONTAINER" >/dev/null 2>&1; then
      is_running=$(docker inspect -f '{{.State.Running}}' "$REUSE_DB_CONTAINER" 2>/dev/null || echo "false")
      if [[ "$is_running" != "true" ]]; then
        ui_notice "Shared postgres container '$REUSE_DB_CONTAINER' exists but is stopped. Starting it..."
        docker start "$REUSE_DB_CONTAINER" >/dev/null
      fi
      REUSE_DB_NETWORK=$(docker inspect "$REUSE_DB_CONTAINER" --format '{{range $k, $v := .NetworkSettings.Networks}}{{$k}}{{end}}')
      return 0
    fi

    if ! ui_confirm "Shared postgres container '$REUSE_DB_CONTAINER' not found. Create it now?" y; then
      ui_error "Cannot continue in reuse mode without a shared postgres container."
      exit 1
    fi

    SHARED_DB_HOST_PATH=$(ui_ask "Shared Postgres host folder" "$SHARED_DB_HOST_PATH")
    docker network inspect "$SHARED_DB_NETWORK" >/dev/null 2>&1 || docker network create "$SHARED_DB_NETWORK" >/dev/null
    mkdir -p "$SHARED_DB_HOST_PATH"
    if ! docker run -d \
      --name "$REUSE_DB_CONTAINER" \
      --network "$SHARED_DB_NETWORK" \
      -e POSTGRES_USER="$DB_USER" \
      -e POSTGRES_PASSWORD="$DB_PASSWORD" \
      -e POSTGRES_DB="$DB_NAME" \
      -v "$SHARED_DB_HOST_PATH:/var/lib/postgresql/data" \
      postgres:16 >/dev/null; then
      ui_error "Failed to create shared postgres container '$REUSE_DB_CONTAINER'."
      exit 1
    fi

    for _i in $(seq 1 30); do
      if docker exec "$REUSE_DB_CONTAINER" pg_isready -U "$DB_USER" -d "$DB_NAME" >/dev/null 2>&1; then
        REUSE_DB_NETWORK="$SHARED_DB_NETWORK"
        DB_HOST="$REUSE_DB_CONTAINER"
        return 0
      fi
      sleep 1
    done
    ui_error "Shared postgres container '$REUSE_DB_CONTAINER' did not become ready in time."
    exit 1
  }

  # Select DB backend (default sqlite, or postgres when the .env file already uses it)
  db_backend_default="sqlite"
  if [[ "${DB_BACKEND:-}" == "postgres" ]]; then
    db_backend_default="postgres"
  fi
  DB_BACKEND=$(ui_choose "Choose database backend" "$db_backend_default" sqlite postgres)

  DB_HOST="mdv-db"
  SQLITE_DB_PATH="${SQLITE_DB_PATH:-/app/mdv/mdv.sqlite3}"
  DB_SCHEMA="$DEPLOYMENT_NAME"

  if [[ "$DB_BACKEND" == "postgres" ]]; then
    if docker container inspect "$REUSE_DB_CONTAINER" >/dev/null 2>&1; then
      REUSE_DB_NETWORK=$(docker inspect "$REUSE_DB_CONTAINER" --format '{{range $k, $v := .NetworkSettings.Networks}}{{$k}}{{end}}')
    fi
    EXISTING_POSTGRES_COUNT=0
    if docker container inspect "$REUSE_DB_CONTAINER" >/dev/null 2>&1; then
      EXISTING_POSTGRES_COUNT=1
    fi
    POSTGRES_MODE="reuse"
    ui_notice "Using shared postgres deployment mode (reuse)."
    DB_USER=$(prompt_variable "DB_USER" false "testuser" | cut -d'=' -f2 | tr -d '\n' | xargs)
    DB_PASSWORD=$(prompt_variable "DB_PASSWORD" true "testpass" | cut -d'=' -f2 | tr -d '\n' | xargs)
    DB_NAME=$(prompt_variable "DB_NAME" false "$DB_NAME" | cut -d'=' -f2 | tr -d '\n' | xargs)
    DB_HOST="$REUSE_DB_CONTAINER"
    ensure_shared_postgres
    DB_HOST=$(prompt_variable "DB_HOST" false "${DB_HOST:-$REUSE_DB_CONTAINER}" | cut -d'=' -f2 | tr -d '\n' | xargs)
  else
    # Keep defaults present in .env for compatibility if user switches backend later.
    DB_USER="${DB_USER:-testuser}"
    DB_PASSWORD="${DB_PASSWORD:-testpass}"
    DB_NAME="${DB_NAME:-mdv}"
    DB_SCHEMA=""
  fi

  if [[ "$DB_BACKEND" == "postgres" ]]; then
    STORAGE_MODE="reuse"
    ui_notice "App data storage prompt skipped for postgres backend."
    if [[ "${PREV_DB_BACKEND:-}" == "sqlite" ]]; then
      if [[ "$PREVIOUS_STORAGE_MODE" == "host" && -n "$PREVIOUS_HOST_DATA_PATH" ]]; then
        if ui_confirm "Switching sqlite->postgres. Remove old host folder '${PREVIOUS_HOST_DATA_PATH}' and its data?" n; then
          REMOVE_OLD_HOST_PATH="1"
        fi
      fi
      if docker volume inspect "${DEPLOYMENT_NAME}_mdv-data" >/dev/null 2>&1; then
        if ui_confirm "Switching sqlite->postgres. Remove old app volume '${DEPLOYMENT_NAME}_mdv-data'?" n; then
          REMOVE_OLD_VOLUME="1"
        fi
      fi
    fi
  else
    if [[ "$DEPLOY_MODE" == "replace" ]]; then
      if [[ "$DEFAULT_STORAGE_MODE" == "host" ]]; then
        ui_notice "Detected existing host-mapped data folder. Defaulting storage mode to host."
      elif [[ "$DEFAULT_STORAGE_MODE" == "reuse" ]]; then
        ui_notice "Detected existing volume-based data mount. Defaulting storage mode to reuse."
      fi
    fi
    STORAGE_MODE=$(ui_choose "Data storage mode" "$DEFAULT_STORAGE_MODE" create reuse host)
    if [[ "$STORAGE_MODE" == "host" ]]; then
      HOST_PATH_DEFAULT="./mdv-data/${DEPLOYMENT_NAME}"
      if [[ "$PREVIOUS_STORAGE_MODE" == "host" && -n "$PREVIOUS_HOST_DATA_PATH" ]]; then
        HOST_PATH_DEFAULT="$PREVIOUS_HOST_DATA_PATH"
      fi
      HOST_DATA_PATH=$(ui_ask "Host folder for /app/mdv" "$HOST_PATH_DEFAULT")
      if [[ "$PREVIOUS_STORAGE_MODE" == "reuse" ]]; then
        if ui_confirm "Switching from named volume to host folder. Remove old volume '${DEPLOYMENT_NAME}_mdv-data'?" n; then
          REMOVE_OLD_VOLUME="1"
        fi
      fi
    elif [[ "$STORAGE_MODE" == "create" && "$PREVIOUS_STORAGE_MODE" == "host" && -n "$PREVIOUS_HOST_DATA_PATH" ]]; then
      if ui_confirm "Switching from host folder to named volume. Remove old host folder '${PREVIOUS_HOST_DATA_PATH}' and its data?" n; then
        REMOVE_OLD_HOST_PATH="1"
      fi
    fi
    if [[ "$DEPLOY_MODE" == "replace" && "$STORAGE_MODE" == "create" ]] && docker volume inspect "${DEPLOYMENT_NAME}_mdv-data" >/dev/null 2>&1; then
      if ui_confirm "Existing data volume '${DEPLOYMENT_NAME}_mdv-data' found. Remove existing data before redeploy?" n; then
        RESET_DATA_VOLUME="1"
      else
        ui_notice "Keeping existing data volume (reusing existing data)."
        STORAGE_MODE="reuse"
      fi
    fi
  fi

  if [[ "$STORAGE_MODE" == "host" ]]; then
    if [[ "$PREVIOUS_STORAGE_MODE" == "host" && -n "$PREVIOUS_HOST_DATA_PATH" && "$PREVIOUS_HOST_DATA_PATH" != "$HOST_DATA_PATH" ]]; then
      if ui_confirm "Previous host folder '${PREVIOUS_HOST_DATA_PATH}' differs. Remove old folder and its data?" n; then
        REMOVE_OLD_HOST_PATH="1"
      fi
    fi
    if [[ -e "$HOST_DATA_PATH" && ! -d "$HOST_DATA_PATH" ]]; then
      ui_error "'$HOST_DATA_PATH' exists but is not a folder."
      exit 1
    fi
    if [[ -d "$HOST_DATA_PATH" ]] && [[ -n "$(ls -A "$HOST_DATA_PATH" 2>/dev/null)" ]]; then
      if ui_confirm "Host folder '$HOST_DATA_PATH' is not empty. Remove existing data before deployment?" n; then
        rm -rf "$HOST_DATA_PATH"/* "$HOST_DATA_PATH"/.[!.]* "$HOST_DATA_PATH"/..?* 2>/dev/null || true
      else
        ui_notice "Keeping existing host folder data."
      fi
    fi
  fi

  POSTGRES_USER=${DB_USER}
  POSTGRES_PASSWORD=${DB_PASSWORD}
  POSTGRES_DB=${DB_NAME}

  # Write new .env file
  {
    echo "# Flask Configuration"
    echo "FLASK_ENV=production"
    echo "PYTHONUNBUFFERED=1"

    echo "# Database Configuration"
    echo "DB_BACKEND=$DB_BACKEND"
    echo "POSTGRES_MODE=$POSTGRES_MODE"
    echo "SQLITE_DB_PATH=$SQLITE_DB_PATH"
    echo "DB_USER=$DB_USER"
    echo "DB_PASSWORD=$DB_PASSWORD"
    echo "DB_NAME=$DB_NAME"
    echo "DB_HOST=$DB_HOST"
    echo "DB_SCHEMA=$DB_SCHEMA"

    echo "POSTGRES_USER=$POSTGRES_USER"
    echo "POSTGRES_PASSWORD=$POSTGRES_PASSWORD"
    echo "POSTGRES_DB=$POSTGRES_DB"

    # Authentication
    if ui_confirm "Enable Authentication?" n; then
      echo "ENABLE_AUTH=1"
      AUTH_METHOD_DEFAULT="dev"
      if [[ "${DEFAULT_AUTH_METHOD:-}" == "auth0" || "${DEFAULT_AUTH_METHOD:-}" == "shibboleth" ]]; then
        AUTH_METHOD_DEFAULT="$DEFAULT_AUTH_METHOD"
      fi
      DEFAULT_AUTH_METHOD=$(ui_choose "Authentication method" "$AUTH_METHOD_DEFAULT" dev auth0 shibboleth)
      OUTPUT_AUTH_METHOD="$DEFAULT_AUTH_METHOD"
      if [[ "$OUTPUT_AUTH_METHOD" == "dev" ]]; then
        OUTPUT_AUTH_METHOD="dummy"
      fi
      echo "DEFAULT_AUTH_METHOD=$OUTPUT_AUTH_METHOD"

      if [[ "$DEFAULT_AUTH_METHOD" == "dev" ]]; then
        DEV_SECRET_VALUE="${FLASK_SECRET_KEY:-change-me-in-production}"
        echo "FLASK_SECRET_KEY=$DEV_SECRET_VALUE"
        echo "$(prompt_variable "LOGIN_REDIRECT_URL" false "/login_dev")"
      elif [[ "$DEFAULT_AUTH_METHOD" == "auth0" ]]; then
        echo "$(prompt_variable "FLASK_SECRET_KEY" true "change-me-in-production")"
        echo "$(prompt_variable "LOGIN_REDIRECT_URL" false "/login")"
        echo "$(prompt_variable "AUTH0_DOMAIN" false)"
        echo "$(prompt_variable "AUTH0_CLIENT_ID" false)"
        echo "$(prompt_variable "AUTH0_CLIENT_SECRET" true)"
        echo "$(prompt_variable "AUTH0_CALLBACK_URL" false)"
        echo "$(prompt_variable "AUTH0_AUDIENCE" false)"
        echo "$(prompt_variable "AUTH0_DB_CONNECTION" false)"
        echo "$(prompt_variable "AUTH0_PUBLIC_KEY_URI" false)"
      else
        echo "$(prompt_variable "FLASK_SECRET_KEY" true "change-me-in-production")"
        echo "$(prompt_variable "LOGIN_REDIRECT_URL" false "/login_sso")"
        echo "$(prompt_variable "SHIBBOLETH_LOGIN_URL" false)"
        echo "$(prompt_variable "SHIBBOLETH_LOGOUT_URL" false)"
      fi
    else
      echo "ENABLE_AUTH=0"
      echo "DEFAULT_AUTH_METHOD=dummy"
    fi
    # Chat
    if ui_confirm "Enable Chat?" n; then
      echo "ENABLE_CHAT=1"
      echo "$(prompt_variable "OPENAI_API_KEY" false)"
    else
      echo "ENABLE_CHAT=0"
    fi
  } > "$env_file"

  ui_success "Environment variables updated and saved to $env_file."
}

# Function to download and run Docker Compose
run_docker_compose() {
  local compose_url=$1
  local compose_file=$(basename "$compose_url")
  local sqlite_override_file="docker-compose.sqlite.yml"
  local deploy_override_file=".docker-deploy.${DEPLOYMENT_NAME}.override.yml"
  local use_local_mdv_image="0"
  local mdv_mount="mdv-data:/app/mdv"
  local escaped_mount=""

  if [ ! -f "$compose_file" ]; then
    ui_status "Downloading $compose_file..."
    if ! curl -O "$compose_url"; then
      ui_error "Failed to download $compose_file."
      exit 1
    fi
  fi

  # The sqlite backend needs this override too; fetch it from the same place as the compose file.
  if [[ "${DB_BACKEND:-sqlite}" == "sqlite" && ! -f "$sqlite_override_file" ]]; then
    ui_status "Downloading $sqlite_override_file..."
    if ! curl -O "${compose_url%/*}/${sqlite_override_file}"; then
      ui_error "Failed to download $sqlite_override_file."
      exit 1
    fi
  fi

  if ! sed -E -i.bak "s/\"[0-9]+:5055\"/\"${APP_PORT}:5055\"/" "$compose_file"; then
    ui_error "Failed to set app port in $compose_file."
    exit 1
  fi

  if [[ "$STORAGE_MODE" == "host" ]]; then
    mkdir -p "$HOST_DATA_PATH"
    mdv_mount="${HOST_DATA_PATH}:/app/mdv"
  fi
  escaped_mount=${mdv_mount//\\/\\\\}
  escaped_mount=${escaped_mount//&/\\&}
  escaped_mount=${escaped_mount//|/\\|}
  escaped_mount=${escaped_mount//\"/\\\"}
  if ! sed -E -i.bak "s|^[[:space:]]*-[[:space:]]*.+:/app/mdv[[:space:]]*$|      - \"${escaped_mount}\"|" "$compose_file"; then
    ui_error "Failed to set data mount in $compose_file."
    exit 1
  fi

  cat > "$deploy_override_file" <<EOF
services:
  mdv_app:
    env_file:
      - "${ENV_FILE}"
EOF

  if [[ "${POSTGRES_MODE:-dedicated}" == "reuse" && -n "${REUSE_DB_NETWORK:-}" ]]; then
    cat >> "$deploy_override_file" <<EOF
    networks:
      - reused_db_net
EOF
  fi

  if [[ "${DB_BACKEND:-sqlite}" == "postgres" && "${POSTGRES_MODE:-dedicated}" != "reuse" ]]; then
    cat >> "$deploy_override_file" <<EOF
  mdv_db:
    container_name: mdv-db
    env_file:
      - "${ENV_FILE}"
EOF
  fi

  if [[ "${POSTGRES_MODE:-dedicated}" == "reuse" && -n "${REUSE_DB_NETWORK:-}" ]]; then
    cat >> "$deploy_override_file" <<EOF
networks:
  reused_db_net:
    external: true
    name: ${REUSE_DB_NETWORK}
EOF
  fi

  if docker image inspect mdvadmin/mdv:stable >/dev/null 2>&1; then
    use_local_mdv_image="1"
    ui_status "Detected local image mdvadmin/mdv:stable. Skipping mdv_app pull."
  fi

  if [[ "$DEPLOY_MODE" == "replace" ]]; then
    ui_status "Stopping existing deployment '${DEPLOYMENT_NAME}'..."
    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" down --remove-orphans || true
    if [[ "$RESET_DATA_VOLUME" == "1" ]]; then
      docker volume rm "${DEPLOYMENT_NAME}_mdv-data" >/dev/null 2>&1 || true
    fi
    if [[ "$REMOVE_OLD_VOLUME" == "1" ]]; then
      docker volume rm "${DEPLOYMENT_NAME}_mdv-data" >/dev/null 2>&1 || true
    fi
    if [[ "$REMOVE_OLD_HOST_PATH" == "1" && -n "$PREVIOUS_HOST_DATA_PATH" ]]; then
      rm -rf "$PREVIOUS_HOST_DATA_PATH" >/dev/null 2>&1 || true
    fi
  fi

  if [[ "${DB_BACKEND:-sqlite}" == "sqlite" ]]; then
    if [ ! -f "$sqlite_override_file" ]; then
      ui_error "Missing $sqlite_override_file in project root."
      exit 1
    fi
    if [[ "$use_local_mdv_image" != "1" ]]; then
      ui_status "Pulling mdv_app image..."
      docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" -f "$deploy_override_file" -f "$sqlite_override_file" pull mdv_app
    fi

    ui_status "Starting Docker Compose (sqlite backend)..."
    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" -f "$deploy_override_file" -f "$sqlite_override_file" up -d --no-deps mdv_app || {
      ui_error "Failed to start Docker Compose for sqlite backend."
      exit 1
    }

    # Ensure legacy postgres service is not left running from previous deploys.
    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" stop mdv_db >/dev/null 2>&1 || true
    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" rm -f mdv_db >/dev/null 2>&1 || true
    docker volume rm "${DEPLOYMENT_NAME}_postgres-data" >/dev/null 2>&1 || true
    if [[ "${PREV_DB_BACKEND:-}" == "postgres" && "${PREV_DB_HOST:-}" == "mdv-db" && -n "${PREV_DB_SCHEMA:-}" ]]; then
      PREV_DB_USER_SAFE="${PREV_DB_USER:-testuser}"
      PREV_DB_NAME_SAFE="${PREV_DB_NAME:-mdv}"
      ui_status "Cleaning previous postgres schema '${PREV_DB_SCHEMA}' from mdv-db..."
      docker exec mdv-db psql -U "$PREV_DB_USER_SAFE" -d "$PREV_DB_NAME_SAFE" -c "DROP SCHEMA IF EXISTS \"${PREV_DB_SCHEMA}\" CASCADE;" >/dev/null 2>&1 || true
      NON_SYSTEM_SCHEMA_COUNT=$(docker exec mdv-db psql -U "$PREV_DB_USER_SAFE" -d "$PREV_DB_NAME_SAFE" -t -A -c "SELECT COUNT(*) FROM information_schema.schemata WHERE schema_name NOT IN ('pg_catalog','information_schema','public') AND schema_name NOT LIKE 'pg_toast%' AND schema_name NOT LIKE 'pg_temp_%';" 2>/dev/null | tr -d '[:space:]')
      if [[ "${NON_SYSTEM_SCHEMA_COUNT:-1}" == "0" ]]; then
        ui_status "No non-system schemas remain in mdv-db. Stopping and removing mdv-db container."
        docker stop mdv-db >/dev/null 2>&1 || true
        docker rm mdv-db >/dev/null 2>&1 || true
      fi
    fi
  elif [[ "${POSTGRES_MODE:-dedicated}" == "reuse" ]]; then
    if [[ "$use_local_mdv_image" != "1" ]]; then
      ui_status "Pulling mdv_app image..."
      docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" -f "$deploy_override_file" pull mdv_app
    fi

    ui_status "Starting Docker Compose (postgres reuse mode, app only)..."
    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" -f "$deploy_override_file" up -d --no-deps mdv_app || {
      ui_error "Failed to start MDV app in postgres reuse mode."
      exit 1
    }

    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" stop mdv_db >/dev/null 2>&1 || true
    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" rm -f mdv_db >/dev/null 2>&1 || true
  else
    if [[ "$use_local_mdv_image" == "1" ]]; then
      ui_status "Pulling postgres image only (mdv_app is local)..."
      docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" -f "$deploy_override_file" pull mdv_db
    else
      ui_status "Pulling stable Docker images..."
      docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" -f "$deploy_override_file" pull
    fi

    ui_status "Starting Docker Compose..."
    docker compose -p "$DEPLOYMENT_NAME" --env-file "$ENV_FILE" -f "$compose_file" -f "$deploy_override_file" up -d || {
      ui_error "Failed to start Docker Compose."
      exit 1
    }
  fi

  ui_success "Docker Compose started successfully!"
}

# Function to open the application in the browser
open_browser() {
  URL="http://localhost:${APP_PORT}"
  ui_success "Application deployed successfully!"
  echo -e "${GREEN} Open $URL in your browser.${NC}" >&2

  if [[ "$UI_MODE" == "gui" ]] && ui_confirm "MDV is deployed. Open $URL in your browser now?" y; then
    if command_exists xdg-open; then
      xdg-open "$URL"
    elif command_exists open; then
      open "$URL"
    else
      ui_error "Could not find a way to open the browser. Open $URL yourself."
    fi
  fi
}

# Main Execution
ui_status "Starting MDV Deployment..."

check_docker
#check_existing_service
prompt_deployment_settings

# Create app_logs directory if it doesn't exist
#mkdir -p app_logs && echo "Ensured app_logs directory exists."

create_or_validate_env_file

DOCKER_COMPOSE_URL="https://raw.githubusercontent.com/Taylor-CCB-Group/MDV/main/docker-compose.yml"
run_docker_compose "$DOCKER_COMPOSE_URL"

open_browser
