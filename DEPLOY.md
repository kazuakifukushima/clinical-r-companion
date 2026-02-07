# GitHub Pages へのデプロイ手順

このプロジェクトは `docs/` フォルダを公開ディレクトリとして設定しています。
以下の手順で GitHub Pages にデプロイできます。

## 1. Gitの準備（初回のみ）

ターミナルで以下のコマンドを実行し、ファイルをコミットします。

```bash
# 全ファイルをステージング
git add .

# コミット
git commit -m "Initial commit: Clinical R Companion"
```

## 2. GitHub リポジトリの作成

1.  [GitHub](https://github.com/) にログインし、右上の「+」アイコンから **[New repository](https://github.com/new)** を選択します。
2.  **Repository name** に名前を入力します（例: `clinical-r-companion`）。
3.  **Public** を選択します（無料版GitHubでPagesを使う場合）。
4.  "Initialize this repository with..." は**何もチェックせず**、空のリポジトリを作成します。
5.  "Create repository" をクリックします。

## 3. GitHub へのプッシュ

リポジトリ作成後の画面に表示されるコマンド（"…or push an existing repository from the command line"）を参考に、以下を実行します。
（`USERNAME` はあなたのGitHubユーザー名に置き換えてください）

```bash
# リモートリポジトリの登録
git remote add origin https://github.com/USERNAME/clinical-r-companion.git

# メインブランチ名を main に変更（念のため）
git branch -M main

# プッシュ（GitHubにアップロード）
git push -u origin main
```

## 4. GitHub Pages の設定

1.  GitHubのリポジトリページで、上部のタブから **[Settings]** をクリックします。
2.  左側のメニューから **[Pages]** をクリックします。
3.  **Build and deployment** セクションで以下を設定します：
    *   **Source**: `Deploy from a branch`
    *   **Branch**: `main` / `docs` (フォルダを **`/ (root)`** ではなく **`/docs`** に変更して Save)
4.  数分待つと、上部に "Your site is live at..." と表示され、URLが生成されます。

## 5. 更新手順

サイトの内容を更新した場合は、以下のコマンドで反映できます。

```bash
# 変更を追加
git add .

# コミット
git commit -m "Update content"

# プッシュ
git push
```
